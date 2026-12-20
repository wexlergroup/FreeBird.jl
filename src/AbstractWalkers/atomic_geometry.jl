# The geometry determines which order parameters apply to a single site family.
const _ATOMIC_SURFACE_GEOMETRIES = Dict{Symbol,DataType}(
    :fcc100     => SquareLattice,
    :fcc110     => GenericLattice,
    :fcc111     => TriangularLattice,
    :fcc211     => GenericLattice,
    :bcc100     => SquareLattice,
    :bcc110     => GenericLattice,
    :bcc111     => TriangularLattice,
    :hcp0001    => TriangularLattice,
    :hcp10m10   => GenericLattice,
    :diamond100 => SquareLattice,
    :diamond111 => TriangularLattice,
)

function _atomic_surface(surface::Union{Symbol,AbstractString})
    normalized = Symbol(lowercase(replace(string(surface), r"[()_\-]" => "")))
    normalized == :hcp1010 && (normalized = :hcp10m10)
    haskey(_ATOMIC_SURFACE_GEOMETRIES, normalized) || throw(ArgumentError(
        "unsupported ASE surface '$surface'; expected one of " *
        join(sort!(string.(collect(keys(_ATOMIC_SURFACE_GEOMETRIES)))), ", ")))
    return normalized
end

function _build_atomic_surface(surface::Symbol, lattice_atom::String,
                               dimensions::Tuple{Int64,Int64,Int64},
                               lattice_constant::Float64,
                               lattice_constant_c::Union{Nothing,Float64}=nothing)
    builder = ase.build.__getattribute__(string(surface))
    if lattice_constant_c === nothing
        return builder(lattice_atom, dimensions; a=lattice_constant)
    end
    return builder(lattice_atom, dimensions;
                   a=lattice_constant, c=lattice_constant_c)
end

# ASE only checks adsorbate symbols when atoms are added to the slab.
function _validate_ase_symbols(symbols, argument::String)
    atomic_numbers = pyimport("ase.data").atomic_numbers
    invalid = [symbol for symbol in symbols if
               !pyconvert(Bool, atomic_numbers.__contains__(symbol)) ||
               pyconvert(Int, atomic_numbers[symbol]) == 0]
    isempty(invalid) || throw(ArgumentError(
        "$argument contains unsupported chemical symbol(s): $invalid"))
    return nothing
end

"""
Return the symmetry-equivalent offsets of an ASE named adsorption site.

ASE supplies one representative per site name. Include the other bridge
orientations and the mirror-related threefold hollows on bcc(110).
"""
function _surface_site_offsets(surface::Symbol, site::String,
                               representative::Tuple{Float64,Float64})
    if site == "bridge" && surface in (:fcc100, :bcc100)
        return [(0.5, 0.0), (0.0, 0.5)]
    elseif site == "bridge" && surface in (:fcc111, :hcp0001)
        return [(0.5, 0.0), (0.0, 0.5), (0.5, 0.5)]
    elseif surface == :bcc110 && site in ("shortbridge", "hollow")
        # In the primitive basis a(1, 0), a(1/2, 1/√2), reflection across
        # the first vector sends (u, v) to (u + v, -v).
        u, v = representative
        return [representative, (mod(u + v, 1.0), mod(-v, 1.0))]
    end
    return [representative]
end

function _fold_surface_sites(sites::Vector{Tuple{Float64,Float64}},
                             cell::Matrix{Float64}; tol::Float64=1e-8)
    inplane = [cell[1, 1] cell[2, 1]; cell[1, 2] cell[2, 2]]
    reciprocal = inv(inplane)
    fractional = Tuple{Float64,Float64}[]
    for (x, y) in sites
        f = mod.(reciprocal * [x, y], 1.0)
        duplicate = any(fractional) do g
            dx, dy = f[1] - g[1], f[2] - g[2]
            hypot(dx - round(dx), dy - round(dy)) <= tol
        end
        duplicate || push!(fractional, (f[1], f[2]))
    end
    return map(fractional) do f
        xy = inplane * collect(f)
        (xy[1], xy[2])
    end
end

function _top_layer_sites(slab)
    positions = pyconvert(Matrix{Float64}, slab.get_positions())
    z_top = maximum(view(positions, :, 3))
    return [(x, y) for (x, y, z) in eachrow(positions) if isapprox(z, z_top; atol=1e-8)]
end

function _ase_surface_sites(slab, surface::Symbol, dimensions::NTuple{3,Int},
                            periodicity::NTuple{3,Bool}, type_of_sites::Vector{String})
    cell = pyconvert(Matrix{Float64}, slab.get_cell())
    if surface == :fcc211
        type_of_sites == ["step_edge_ontop"] || throw(ArgumentError(
            "ASE's fcc211 builder provides no named adsorption sites; " *
            "AtomicLattice supports the highest step-edge orbit as " *
            "type_of_sites=[\"step_edge_ontop\"]"))
        return _fold_surface_sites(_top_layer_sites(slab), cell)
    end

    info = slab.info["adsorbate_info"]
    named = info["sites"]
    available = sort!(pyconvert(Vector{String}, pylist(named.keys())))
    invalid = filter(site -> site ∉ available, type_of_sites)
    isempty(invalid) || throw(ArgumentError(
        "adsorption site type(s) $(invalid) are not available on $surface; " *
        "ASE provides $(available)"))

    unit_cell = pyconvert(Matrix{Float64}, info["cell"])
    nx, ny, _ = dimensions
    sites = Tuple{Float64,Float64}[]
    for site in type_of_sites
        if site == "ontop" && surface != :fcc100
            append!(sites, _top_layer_sites(slab))
            continue
        end
        raw = pyconvert(Vector{Float64}, named[site])
        representative = (raw[1], raw[2])
        for offset in _surface_site_offsets(surface, site, representative)
            # Omit bridges and hollows that would cross an open fcc(100) edge.
            ni = nx - (!periodicity[1] && !iszero(offset[1]))
            nj = ny - (!periodicity[2] && !iszero(offset[2]))
            for j in 0:(nj - 1), i in 0:(ni - 1)
                u, v = i + offset[1], j + offset[2]
                push!(sites,
                      (u * unit_cell[1, 1] + v * unit_cell[2, 1],
                       u * unit_cell[1, 2] + v * unit_cell[2, 2]))
            end
        end
    end
    return _fold_surface_sites(sites, cell)
end

# ASE slabs can have zero height. Only the two in-plane vectors are needed.
@inline function _image_distance(cell, dx, dy, i, j)
    x = dx + cell[1, 1] * i + cell[1, 2] * j
    y = dy + cell[2, 1] * i + cell[2, 2] * j
    return sqrt(x^2 + y^2)
end

# An image within radius r has fractional coordinate k bounded by
# r * norm(row_k(inv(cell))). This also holds for skew surface cells.
@inline function _image_range(reciprocal, k, periodic, dx, dy, radius)
    periodic || return 0:0
    a, b = reciprocal[k, 1], reciprocal[k, 2]
    f = a * dx + b * dy
    bound = radius * sqrt(a^2 + b^2)
    slack = 32 * eps(Float64) * max(abs(f) + bound, 1.0)
    return ceil(Int, -f - bound - slack):floor(Int, -f + bound + slack)
end

function _atomic_minimum_image_distance(cell, reciprocal, periodicity, pos_i, pos_j)
    dx, dy = pos_j[1] - pos_i[1], pos_j[2] - pos_i[2]
    # Rounding gives an upper bound, but can miss the nearest image on a skew cell.
    i = periodicity[1] ? -round(Int, reciprocal[1, 1] * dx + reciprocal[1, 2] * dy) : 0
    j = periodicity[2] ? -round(Int, reciprocal[2, 1] * dx + reciprocal[2, 2] * dy) : 0
    best = _image_distance(cell, dx, dy, i, j)
    xs = _image_range(reciprocal, 1, periodicity[1], dx, dy, best)
    ys = _image_range(reciprocal, 2, periodicity[2], dx, dy, best)
    for x in xs, y in ys
        best = min(best, _image_distance(cell, dx, dy, x, y))
    end
    return best
end

function _atomic_neighbors(cell, positions, periodicity, cutoffs; image_multiplicity=false)
    reciprocal = inv(cell[1:2, 1:2])
    sites = axes(positions, 1)
    neighbors = [[Int[] for _ in cutoffs] for _ in sites]
    collapsed = zeros(Int, length(cutoffs))
    radius = last(cutoffs)
    for i in sites, j in sites
        dx = positions[j, 1] - positions[i, 1]
        dy = positions[j, 2] - positions[i, 2]
        xs = _image_range(reciprocal, 1, periodicity[1], dx, dy, radius)
        ys = _image_range(reciprocal, 2, periodicity[2], dx, dy, radius)
        nearest = length(cutoffs) + 1
        for x in xs, y in ys
            i == j && x == 0 && y == 0 && continue
            shell = searchsortedfirst(cutoffs, _image_distance(cell, dx, dy, x, y))
            shell > length(cutoffs) && continue
            if image_multiplicity
                push!(neighbors[i][shell], j)
            else
                collapsed[shell] += 1
                nearest = min(nearest, shell)
            end
        end
        # Retain one image per distinct site, including when several images tie.
        if !image_multiplicity && i != j && nearest <= length(cutoffs)
            push!(neighbors[i][nearest], j)
            collapsed[nearest] -= 1
        end
    end
    if any(>(0), collapsed)
        @warn "Neighbor shells wrap the periodic cell. Discarded image counts by shell: $collapsed. " *
              "Use image_multiplicity=true to count all periodic images."
    end
    return neighbors
end

# The first k multiples of any periodic cell vector give k candidate radii.
# Find the next distinct distance in each pass without storing all image pairs.
function _periodic_shells(positions, cell, reciprocal, periodicity, n_shells)
    period = minimum(norm(view(cell, :, k)) for k in 1:2 if periodicity[k])
    sites = axes(positions, 1)
    shells = Float64[]
    for shell in 1:n_shells
        previous = isempty(shells) ? 0.0 : last(shells)
        radius = shell * period
        best = Inf
        for i in sites, j in i:last(sites)
            dx = positions[j, 1] - positions[i, 1]
            dy = positions[j, 2] - positions[i, 2]
            bound = min(radius, best)
            xs = _image_range(reciprocal, 1, periodicity[1], dx, dy, bound)
            ys = _image_range(reciprocal, 2, periodicity[2], dx, dy, bound)
            for x in xs, y in ys
                d = _image_distance(cell, dx, dy, x, y)
                previous < d < best || continue
                isapprox(d, previous; rtol=1e-8, atol=1e-10) && continue
                best = d
            end
        end
        isfinite(best) || throw(ArgumentError("could not resolve periodic shell $shell"))
        push!(shells, best)
    end
    return shells
end

function _site_shell_cutoffs(positions::Matrix{Float64}, cell::Matrix{Float64},
                             periodicity::Tuple{Bool,Bool,Bool}, n_shells::Int;
                             image_multiplicity::Bool=false)
    n_shells == 0 && return Float64[]
    supercell = permutedims(cell) # ASE stores cell vectors as rows
    reciprocal = inv(supercell[1:2, 1:2])
    if image_multiplicity && (periodicity[1] || periodicity[2])
        shells = _periodic_shells(positions, supercell, reciprocal, periodicity, n_shells)
        return shells .* (1 + 1e-8)
    end

    n_sites = size(positions, 1)
    n_sites >= 2 || throw(ArgumentError(
        "at least two adsorption sites are required without periodic images"))
    distances = Float64[]
    for i in 1:(n_sites - 1), j in (i + 1):n_sites
        d = _atomic_minimum_image_distance(
            supercell, reciprocal, periodicity,
            view(positions, i, :), view(positions, j, :))
        d > 1e-10 && push!(distances, d)
    end
    sort!(distances)
    shells = Float64[]
    for d in distances
        (isempty(shells) || !isapprox(d, last(shells); rtol=1e-8, atol=1e-10)) &&
            push!(shells, d)
    end
    length(shells) >= n_shells || throw(ArgumentError(
        "requested $n_shells adsorption-site neighbor shells, but this lattice " *
        "contains only $(length(shells)) distinct nonzero periodic distances"))
    return shells[1:n_shells] .* (1 + 1e-8)
end

"""
Build one site-index point-inversion map used by a geometric cluster move.

An empty row means the selected adsorption-site set is not closed under
periodic point inversion about `pivot`. A nonempty row is checked as both a
bijection and an involution. Building only the requested pivot keeps storage
linear in the number of sites.
"""
function _build_atomic_reflection_row(
        sites::Vector{Tuple{Float64,Float64}}, cell::Matrix{Float64},
        periodicity::Tuple{Bool,Bool,Bool}, tol::Float64, pivot::Int)
    periodicity[1] && periodicity[2] || return Int[]
    inplane = [cell[1, 1] cell[2, 1]; cell[1, 2] cell[2, 2]]
    inv_inplane = inv(inplane)
    fractional = [mod.(inv_inplane * [x, y], 1.0) for (x, y) in sites]
    n = length(sites)
    fractional_tol = tol / minimum(svdvals(inplane))
    n_bins = max(1, floor(Int, 1 / max(fractional_tol, eps(Float64))))
    bucket(f) = (mod(floor(Int, mod(f[1], 1.0) * n_bins), n_bins),
                 mod(floor(Int, mod(f[2], 1.0) * n_bins), n_bins))
    buckets = Dict{Tuple{Int,Int},Vector{Int}}()
    for (site, f) in enumerate(fractional)
        push!(get!(buckets, bucket(f), Int[]), site)
    end

    checkbounds(sites, pivot)
    row = zeros(Int, n)
    for site in 1:n
        reflected = mod.(2 .* fractional[pivot] .- fractional[site], 1.0)
        best = 0
        best_distance = Inf
        base = bucket(reflected)
        for di in -1:1, dj in -1:1
            key = (mod(base[1] + di, n_bins), mod(base[2] + dj, n_bins))
            for candidate in get(buckets, key, Int[])
                delta = fractional[candidate] .- reflected
                delta .-= round.(delta)
                distance = norm(inplane * delta)
                if distance < best_distance
                    best = candidate
                    best_distance = distance
                end
            end
        end
        best_distance <= tol || return Int[]
        row[site] = best
    end
    length(unique(row)) == n || return Int[]
    all(row[row[site]] == site for site in 1:n) || return Int[]
    return row
end
