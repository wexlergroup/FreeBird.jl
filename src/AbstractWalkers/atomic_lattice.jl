"""
    AtomicLattice{C,G}(; lattice_atom, surface=:fcc100, supercell_dimensions,
                       lattice_constant, lattice_constant_c=nothing, periodicity,
                       adsorbate_atoms, coverage=0.5, components=nothing,
                       num_nearest_neighbors, type_of_sites, adsorbate_height=1.0,
                       image_multiplicity=false)

Construct an adsorption lattice on an ASE slab. `C` is the number of distinct
elements in `adsorbate_atoms`. The surface builder determines the geometry `G`.

- `SquareLattice` supports fcc100, bcc100 and diamond100.
- `TriangularLattice` supports fcc111, bcc111, hcp0001 and diamond111.
- `GenericLattice` supports fcc110, fcc211, bcc110 and hcp10m10.

`supercell_dimensions = (nx, ny, nz)` gives the ASE surface repeats and layer
count. Specify the substrate element in `lattice_atom` and lengths in Å.
For hcp surfaces, `lattice_constant_c` overrides the default c-axis length.
For `:fcc211`, choose `nx` divisible by three and set
`type_of_sites=["step_edge_ontop"]`. For `:hcp10m10`, choose an even `ny`.
Use `periodicity = (true, true, false)`. Only fcc100 allows open in-plane edges.

`type_of_sites` selects the adsorption sites in `all_sites`. On bcc110,
`shortbridge` and `hollow` each supply two sites per primitive cell, while
`longbridge` and `ontop` each supply one. Use local swaps for bcc110 hollows
because inversion about a hollow does not preserve the set of sites.
On hcp10m10, `ontop` selects the highest ridge. All species share a fixed
`adsorbate_height` above the top layer.

`coverage` sets the total occupied fraction, rounded to a whole number of
sites and divided as evenly as possible among species. Override it with
`components`, either counts per species or mutually exclusive Boolean site
masks. Call [`sync_ase_lattice!`](@ref) after changing occupations and before
reading `ase_lattice` directly.

Set `num_nearest_neighbors` to the number of distance shells required, or
zero to skip neighbor construction. By default each distinct site contributes
only its nearest image. Set `image_multiplicity=true` to count every image
within each shell, including periodic images of the central site.
"""
mutable struct AtomicLattice{C,G} <: AbstractLattice
    lattice_atom::String
    surface::Symbol
    adsorbate_atoms::Vector{String}
    supercell_dimensions::Tuple{Int64, Int64, Int64}
    lattice_constant::Float64
    lattice_constant_c::Union{Nothing,Float64}
    periodicity::Tuple{Bool, Bool, Bool}
    lattice_positions::Matrix{Float64}
    num_nearest_neighbors::Int64
    image_multiplicity::Bool
    cutoff_radii::Vector{Float64}
    neighbors::Vector{Vector{Vector{Int}}}
    type_of_sites::Vector{String}
    all_sites::Vector{Tuple{Float64, Float64}}
    geometry_fingerprint::UInt64

    components::Vector{Vector{Bool}}
    reflection_row::Vector{Int}
    reflection_pivot::Int
    adsorbate_height::Float64

    ase_lattice::Py
    synced_components::Vector{Vector{Bool}}
    synced_adsorbate_atoms::Vector{String}
    synced_adsorbate_height::Float64
    ase_cache_fingerprint::UInt64

    function AtomicLattice{C,G}(;
        lattice_atom::String,
        surface::Union{Symbol,AbstractString}=:fcc100,
        supercell_dimensions::Tuple{Int64, Int64, Int64},
        lattice_constant::Float64,
        lattice_constant_c::Union{Nothing,Float64} = nothing,
        periodicity::Tuple{Bool, Bool, Bool},
        adsorbate_atoms::Vector{String},
        coverage::Float64 = 0.5,
        components::Union{Nothing,AbstractVector{<:Integer},
                          AbstractVector{<:AbstractVector{Bool}}}=nothing,
        num_nearest_neighbors::Int64,
        type_of_sites::Vector{String},
        adsorbate_height::Float64 = 1.0,
        image_multiplicity::Bool = false
    ) where {C,G}

        C isa Int && C > 0 || throw(ArgumentError(
            "AtomicLattice component count must be a positive Int, " *
            "got $C::$(typeof(C))"))
        G isa Type && G <: LatticeGeometry || throw(ArgumentError(
            "AtomicLattice geometry must be a LatticeGeometry type, got $G"))
        surface = _atomic_surface(surface)
        expected_geometry = _ATOMIC_SURFACE_GEOMETRIES[surface]
        G === expected_geometry || throw(ArgumentError(
            "ASE surface $surface uses $(nameof(expected_geometry)) in AtomicLattice, " *
            "but the requested geometry is $(nameof(G))"))
        !periodicity[3] || throw(ArgumentError(
            "AtomicLattice requires a non-periodic z direction because ASE " *
            "surface builders provide no out-of-plane cell vector; got " *
            "periodicity=$periodicity"))
        if surface != :fcc100 && !(periodicity[1] && periodicity[2])
            throw(ArgumentError(
                "AtomicLattice surface $surface requires periodic " *
                "x and y boundaries so ASE named adsorption sites form a " *
                "complete lattice; got periodicity=$periodicity"))
        end
        isfinite(lattice_constant) && lattice_constant > 0 || throw(ArgumentError(
            "lattice_constant must be finite and positive, got $lattice_constant"))
        if lattice_constant_c !== nothing
            surface in (:hcp0001, :hcp10m10) || throw(ArgumentError(
                "lattice_constant_c is supported only for hcp surfaces, got $surface"))
            isfinite(lattice_constant_c) && lattice_constant_c > 0 ||
                throw(ArgumentError("lattice_constant_c must be finite and positive, " *
                                    "got $lattice_constant_c"))
        end
        all(>(0), supercell_dimensions) || throw(ArgumentError(
            "supercell_dimensions must be positive, got $supercell_dimensions"))
        if surface == :fcc211 && supercell_dimensions[1] % 3 != 0
            throw(ArgumentError(
                "ASE fcc211 requires supercell_dimensions[1] divisible by 3; " *
                "got $(supercell_dimensions[1])"))
        elseif surface == :hcp10m10 && isodd(supercell_dimensions[2])
            throw(ArgumentError(
                "ASE hcp10m10 requires an even supercell_dimensions[2]; " *
                "got $(supercell_dimensions[2])"))
        end
        isfinite(coverage) && 0.0 <= coverage <= 1.0 || throw(ArgumentError(
            "coverage must be finite and between 0 and 1, got $coverage"))
        isfinite(adsorbate_height) || throw(ArgumentError(
            "adsorbate_height must be finite, got $adsorbate_height"))
        num_nearest_neighbors >= 0 || throw(ArgumentError(
            "num_nearest_neighbors must be nonnegative, got $num_nearest_neighbors"))

        num_adsorbates = length(adsorbate_atoms)

        if num_adsorbates != C
            throw(ArgumentError("For a $C-adsorbate system, got $num_adsorbates adsorbates"))
        end
        all(!isempty, adsorbate_atoms) || throw(ArgumentError(
            "adsorbate atom symbols must be non-empty"))
        length(unique(adsorbate_atoms)) == length(adsorbate_atoms) ||
            throw(ArgumentError(
                "adsorbate atom symbols must be unique, got $adsorbate_atoms"))
        _validate_ase_symbols((lattice_atom,), "lattice_atom")
        _validate_ase_symbols(adsorbate_atoms, "adsorbate_atoms")
        isempty(type_of_sites) && throw(ArgumentError(
            "type_of_sites must select at least one adsorption-site family"))
        length(unique(type_of_sites)) == length(type_of_sites) || throw(ArgumentError(
            "type_of_sites may not contain duplicates, got $type_of_sites"))
        adsorbate_atoms = copy(adsorbate_atoms)
        type_of_sites = copy(type_of_sites)

        slab = _build_atomic_surface(
            surface, lattice_atom, supercell_dimensions, lattice_constant,
            lattice_constant_c)
        # Tag zero is reserved for adsorbates, even on untagged fcc211 slabs.
        substrate_tags = pyconvert(Vector{Int}, slab.get_tags())
        any(==(0), substrate_tags) &&
            slab.set_tags([tag == 0 ? 1 : tag for tag in substrate_tags])
        slab.set_pbc(periodicity)

        all_sites = _ase_surface_sites(slab, surface, supercell_dimensions,
                                       periodicity, type_of_sites)
        isempty(all_sites) && throw(ArgumentError(
            "no adsorption sites produced for type_of_sites=$type_of_sites " *
            "with dimensions=$supercell_dimensions and periodicity=$periodicity"))
        cell = pyconvert(Matrix{Float64}, slab.get_cell())
        lattice_positions = hcat(first.(all_sites), last.(all_sites),
                                 zeros(length(all_sites)))
        cutoff_radii = _site_shell_cutoffs(
            lattice_positions, cell, periodicity, num_nearest_neighbors;
            image_multiplicity)
        neighbors = if isempty(cutoff_radii)
            [Vector{Int}[] for _ in 1:length(all_sites)]
        else
            _atomic_neighbors(permutedims(cell), lattice_positions, periodicity,
                              cutoff_radii; image_multiplicity)
        end
        component_masks = _atomic_component_masks(C, length(all_sites), coverage, components)

        lattice = new{C,G}(lattice_atom, surface, adsorbate_atoms, supercell_dimensions,
                           lattice_constant, lattice_constant_c, periodicity,
                           lattice_positions,
                           num_nearest_neighbors, image_multiplicity,
                           cutoff_radii, neighbors,
                           type_of_sites, all_sites, UInt64(0), component_masks,
                           Int[], 0, adsorbate_height,
                           slab, Vector{Bool}[], String[], NaN,
                           UInt64(0))
        lattice.geometry_fingerprint = _atomic_geometry_fingerprint(lattice)
        return sync_ase_lattice!(lattice)
    end
end

function _atomic_component_masks(C, n_sites, coverage, components)
    if components isa AbstractVector{<:AbstractVector{Bool}}
        length(components) == C || throw(ArgumentError(
            "For a $C-adsorbate system, got $(length(components)) component masks"))
        component_masks = [Vector{Bool}(mask) for mask in components]
        _validate_atomic_components(component_masks, n_sites)
        return component_masks
    end

    component_masks = [fill(false, n_sites) for _ in 1:C]
    if components === nothing
        occupied = falses(n_sites)
        n_occupied = round(Int, coverage * n_sites)
        if n_occupied == n_sites
            occupied .= true
        elseif n_occupied > 0
            occupied[randperm(n_sites)[1:n_occupied]] .= true
        end
        selected_sites = C == 1 ? findall(occupied) : shuffle(findall(occupied))
        for (k, site) in enumerate(selected_sites)
            component_masks[mod1(k, C)][site] = true
        end
    else
        length(components) == C || throw(ArgumentError(
            "For a $C-adsorbate system, got $(length(components)) component counts"))
        all(>=(0), components) || throw(ArgumentError(
            "component counts must be nonnegative, got $components"))
        total_requested = 0
        for count in components
            count <= n_sites - total_requested || throw(ArgumentError(
                "component counts $components exceed the adsorption lattice " *
                "capacity of $(n_sites) sites"))
            total_requested += count
        end
        shuffled = if total_requested == 0
            Int[]
        elseif C == 1 && total_requested == n_sites
            collect(1:n_sites)
        else
            randperm(n_sites)[1:total_requested]
        end
        cursor = 1
        for c in 1:C
            n = components[c]
            component_masks[c][shuffled[cursor:(cursor + n - 1)]] .= true
            cursor += n
        end
    end
    return component_masks
end

# Julia's array hash can sample entries. Check every site and shell so an
# interior edit cannot silently change a neighbor list or site assignment.
_geometry_hash(value, seed) = hash(value, seed)
function _geometry_hash(values::AbstractArray, seed)
    state = hash(size(values), seed)
    for value in values
        state = _geometry_hash(value, state)
    end
    return state
end

function _atomic_geometry_fingerprint(lattice::AtomicLattice)
    state = hash((lattice.lattice_atom, lattice.surface, lattice.supercell_dimensions,
                  lattice.lattice_constant, lattice.lattice_constant_c, lattice.periodicity,
                  lattice.num_nearest_neighbors, lattice.image_multiplicity))
    state = _geometry_hash(lattice.lattice_positions, state)
    state = _geometry_hash(lattice.cutoff_radii, state)
    state = _geometry_hash(lattice.neighbors, state)
    state = _geometry_hash(lattice.type_of_sites, state)
    return _geometry_hash(lattice.all_sites, state)
end

function _atomic_ase_cache_fingerprint(slab)
    cell = pyconvert(Matrix{Float64}, slab.get_cell())
    pbc = pyconvert(Vector{Bool}, slab.get_pbc())
    # A calculator may read any ASE array, constraint or metadata entry.
    state = pytuple((slab.arrays, slab.info, slab.constraints, slab.get_celldisp()))
    payload = pyconvert(Vector{UInt8}, _PY_PICKLE.dumps(state; protocol=5))
    # Array hashing can sample long vectors. String hashes the entire byte
    # sequence, including interior positions and atomic numbers on large slabs.
    return hash((size(cell), Tuple(cell), Tuple(pbc), String(payload)))
end

function _validate_atomic_ase_cache(lattice::AtomicLattice)
    if lattice.ase_cache_fingerprint != 0 &&
       _atomic_ase_cache_fingerprint(lattice.ase_lattice) !=
           lattice.ase_cache_fingerprint
        throw(ArgumentError(
            "AtomicLattice.ase_lattice is a derived cache and may not be " *
            "mutated directly; update the lattice state through its Julia API"))
    end
    return nothing
end

function _ensure_atomic_reflection_row!(lattice::AtomicLattice, pivot::Int)
    _validate_atomic_components(lattice)
    _validate_atomic_ase_cache(lattice)
    lattice.reflection_pivot == pivot && return lattice.reflection_row
    cell = pyconvert(Matrix{Float64}, lattice.ase_lattice.get_cell())
    tol = isempty(lattice.cutoff_radii) ?
        maximum(norm(view(cell, k, 1:2)) for k in 1:2) * 1e-8 :
        first(lattice.cutoff_radii) * 1e-6
    lattice.reflection_row = _build_atomic_reflection_row(
        lattice.all_sites, cell, lattice.periodicity, tol, pivot)
    lattice.reflection_pivot = pivot
    return lattice.reflection_row
end

function merge_components(lattice::AtomicLattice)
    labels = zeros(Int, num_sites(lattice))
    for (c, mask) in enumerate(lattice.components)
        labels[mask] .= c
    end
    return labels
end

# Copying a PythonCall wrapper alone would leave both lattices sharing a slab.
function Base.deepcopy_internal(lattice::AtomicLattice, stackdict::IdDict)
    haskey(stackdict, lattice) && return stackdict[lattice]

    copied = invoke(Base.deepcopy_internal, Tuple{Any, IdDict}, lattice, stackdict)
    copied.ase_lattice = _PY_COPY.deepcopy(lattice.ase_lattice)
    return copied
end

function _validate_atomic_components(
        components::AbstractVector{<:AbstractVector{Bool}}, n_sites::Int)
    all(length(mask) == n_sites for mask in components) || throw(DimensionMismatch(
        "every AtomicLattice component mask must have $n_sites entries"))
    for site in 1:n_sites
        sum(mask[site] for mask in components) <= 1 || throw(ArgumentError(
            "AtomicLattice component masks overlap at site $site"))
    end
    return nothing
end

function _validate_atomic_components(lattice::AtomicLattice{C}) where C
    _atomic_geometry_fingerprint(lattice) == lattice.geometry_fingerprint ||
        throw(ArgumentError(
            "AtomicLattice geometry is fixed at construction; construct a new " *
            "lattice instead of mutating geometry-defining fields"))
    length(lattice.components) == C || throw(DimensionMismatch(
        "AtomicLattice{$C} must contain exactly $C component masks, got " *
        "$(length(lattice.components))"))
    length(lattice.adsorbate_atoms) == C || throw(DimensionMismatch(
        "AtomicLattice{$C} must contain exactly $C adsorbate symbols, got " *
        "$(length(lattice.adsorbate_atoms))"))
    all(!isempty, lattice.adsorbate_atoms) || throw(ArgumentError(
        "AtomicLattice adsorbate symbols must be non-empty"))
    length(unique(lattice.adsorbate_atoms)) == C || throw(ArgumentError(
        "AtomicLattice adsorbate symbols must be unique, got " *
        "$(lattice.adsorbate_atoms)"))
    isfinite(lattice.adsorbate_height) || throw(ArgumentError(
        "AtomicLattice adsorbate_height must be finite"))
    return _validate_atomic_components(lattice.components, num_sites(lattice))
end

"""
    coverage(lattice::AtomicLattice)

Fractional coverage derived directly from the component occupation masks.
"""
coverage(lattice::AtomicLattice) =
    sum(sum, lattice.components) / length(lattice.all_sites)

"""
    nn_distance(lattice::AtomicLattice)

Shortest primitive in-plane translation of the selected substrate's highest
atom orbit.
"""
function nn_distance(lattice::AtomicLattice)
    _validate_atomic_components(lattice)
    _validate_atomic_ase_cache(lattice)
    if lattice.surface in (:fcc211, :hcp10m10)
        cell = pyconvert(Matrix{Float64}, lattice.ase_lattice.get_cell())
        nx, ny, _ = lattice.supercell_dimensions
        if lattice.surface == :hcp10m10
            # Alternating rows have different heights; the highest ridge
            # repeats once for every two rows along cell vector 2.
            return min(norm(view(cell, 1, 1:2)) / nx,
                       norm(view(cell, 2, 1:2)) / (ny ÷ 2))
        end
        # ASE's fcc211 builder groups the first size dimension in triples:
        # a size of `nx` contains `nx / 3` primitive repeats along cell vector 1.
        return min(norm(view(cell, 1, 1:2)) / (nx ÷ 3),
                   norm(view(cell, 2, 1:2)) / ny)
    end
    info = lattice.ase_lattice.info["adsorbate_info"]
    primitive = pyconvert(Matrix{Float64}, info["cell"])
    a = collect(view(primitive, 1, :))
    b = collect(view(primitive, 2, :))
    return minimum((norm(a), norm(b), norm(a - b), norm(a + b)))
end


"""
    sync_ase_lattice!(lattice::AtomicLattice)

Update the cached ASE slab from the occupation masks, species and adsorption
height. Adsorbates have tag zero. Substrate atoms have positive tags.
Changes to the slab or site geometry outside the lattice API are rejected.
"""
function sync_ase_lattice!(lattice::AtomicLattice)
    _validate_atomic_components(lattice)
    _validate_atomic_ase_cache(lattice)
    symbols_changed = lattice.adsorbate_atoms != lattice.synced_adsorbate_atoms
    symbols_changed && _validate_ase_symbols(
        lattice.adsorbate_atoms, "adsorbate_atoms")
    lattice.components == lattice.synced_components &&
        !symbols_changed &&
        lattice.adsorbate_height == lattice.synced_adsorbate_height &&
        return lattice

    # Rebuild on an independent frame so a Python-side failure (for example,
    # an invalid adsorbate symbol) cannot leave the live cache half-updated.
    slab = lattice.ase_lattice.copy()
    slab.info = _PY_COPY.deepcopy(slab.info)
    tags = pyconvert(Vector{Int}, slab.get_tags())
    ads = findall(==(0), tags)
    if !isempty(ads)
        slab.__delitem__(pylist([i - 1 for i in reverse(ads)]))
    end

    # ASE translates the group relative to its first atom. Anchor it at its
    # own site so only the common adsorption height changes.
    occupied = [(symbol, site)
                for (symbol, mask) in zip(lattice.adsorbate_atoms, lattice.components)
                for site in findall(mask)]
    if !isempty(occupied)
        sites = last.(occupied)
        atoms = ase.Atoms(pylist(first.(occupied)); positions=lattice.lattice_positions[sites, :])
        ase.build.add_adsorbate(slab, atoms; height=lattice.adsorbate_height,
                                position=lattice.all_sites[first(sites)])
    end

    # Finish every operation that can allocate or cross the Python boundary
    # before replacing the live cache.
    synced_components = copy.(lattice.components)
    synced_adsorbate_atoms = copy(lattice.adsorbate_atoms)
    cache_fingerprint = _atomic_ase_cache_fingerprint(slab)

    lattice.ase_lattice = slab
    lattice.synced_components = synced_components
    lattice.synced_adsorbate_atoms = synced_adsorbate_atoms
    lattice.synced_adsorbate_height = lattice.adsorbate_height
    lattice.ase_cache_fingerprint = cache_fingerprint
    return lattice
end

num_lattice_components(lattice::AtomicLattice{C,G}) where {C,G} = C

"""
    num_sites(lattice::AtomicLattice)

Return the total number of adsorption sites across all selected site families.
"""
num_sites(lattice::AtomicLattice) = length(lattice.all_sites)
occupied_site_count(lattice::AtomicLattice) = sum.(lattice.components)

function _atomic_site_fractions(lattice::AtomicLattice)
    _, reciprocal, _, _ = _motif_geometry(lattice)
    return [(mod(reciprocal[1, 1] * x + reciprocal[1, 2] * y, 1.0),
             mod(reciprocal[2, 1] * x + reciprocal[2, 2] * y, 1.0))
            for (x, y) in lattice.all_sites]
end

# Sum symmetry-related peak intensities using the same fractional positions.
function _atomic_bragg(lattice::AtomicLattice{1}, peaks)
    lattice.periodicity[1] && lattice.periodicity[2] || throw(ArgumentError(
        "bragg_amplitude for AtomicLattice requires periodic x and y boundaries"))
    fractions = _atomic_site_fractions(lattice)
    occupied = occupied_indices(lattice)
    intensity = 0.0
    for (m, n) in peaks
        z = 0.0 + 0.0im
        for site in occupied
            x, y = fractions[site]
            z += cispi(2 * (m * x + n * y))
        end
        intensity += abs2(z)
    end
    return sqrt(intensity) / num_sites(lattice)
end

bragg_amplitude(lattice::AtomicLattice{1}, m::Int, n::Int) =
    _atomic_bragg(lattice, ((m, n),))

function _atomic_order(lattice::AtomicLattice{1}, period, modes)
    d1, d2, _ = lattice.supercell_dimensions
    num_sites(lattice) == d1 * d2 || throw(ArgumentError(
        "order parameters require one adsorption site per primitive cell"))
    period >= 2 && d1 % period == 0 && d2 % period == 0 || throw(ArgumentError(
        "period $period must be at least two and divide both dimensions ($d1, $d2)"))
    peaks = ((m * (d1 ÷ period), n * (d2 ÷ period)) for (m, n) in modes)
    return _atomic_bragg(lattice, peaks)
end

order_parameter_c2x2(lattice::AtomicLattice{1,SquareLattice}) =
    _atomic_order(lattice, 2, ((1, 1),))

order_parameter_stripe(lattice::AtomicLattice{1,SquareLattice}; period::Int=2) =
    _atomic_order(lattice, period, ((1, 0), (0, 1)))

"""
    order_parameter_sqrt3(lattice::AtomicLattice{1,TriangularLattice}) -> Float64

Three-sublattice order parameter for a one-site triangular adsorption lattice,
evaluated at a K point of the primitive ASE surface cell.  A perfect
(sqrt(3) x sqrt(3))R30-degree overlayer at coverage 1/3 returns `1/3`.

The selected adsorption-site family must form exactly one translational orbit
(`num_sites(lattice) == d1*d2`), and both in-plane dimensions must be divisible
by three so the ordered state closes across the periodic boundaries.
"""
order_parameter_sqrt3(lattice::AtomicLattice{1,TriangularLattice}) =
    _atomic_order(lattice, 3, ((1, -1),))

"""
    order_parameter_p2x2(lattice::AtomicLattice{1,TriangularLattice}) -> Float64

Orientation-independent p(2x2) order parameter for a one-site triangular
adsorption lattice.  It is the quadrature sum of the three primitive-cell M
points. A perfect p(2x2) overlayer at coverage 1/4 returns `sqrt(3)/4`.
Both in-plane dimensions must be even.
"""
order_parameter_p2x2(lattice::AtomicLattice{1,TriangularLattice}) =
    _atomic_order(lattice, 2, ((1, 0), (0, 1), (1, 1)))

"""
    replicate_walkers(template::AtomicLattice, K::Int)

Create `K` lattice walkers with the same initial occupations as `template`.
Each walker has its own occupation masks and ASE slab.
"""
function replicate_walkers(template::AtomicLattice, K::Int)
    K >= 0 || throw(ArgumentError("K must be nonnegative, got $K"))
    return [LatticeWalker(deepcopy(template), energy=0.0u"eV", iter=0)
            for _ in 1:K]
end
