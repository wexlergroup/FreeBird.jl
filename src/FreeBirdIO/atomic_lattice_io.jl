@inline function _has_atomic_lattice_metadata(data, key=identity)
    # A damaged marker must not silently turn a FreeBird checkpoint into an
    # AtomWalker. Individual metadata keys can also occur in ordinary files.
    return isequal(get(data, key(:freebird_walker), nothing), "AtomicLattice") ||
           (haskey(data, key(:atomic_lattice_schema)) &&
            haskey(data, key(:component_occupations)) &&
            haskey(data, key(:site_geometry_fingerprint)) &&
            haskey(data, key(:energy_convention)))
end

function _config_with_pbc(frame, pbc)
    atoms = Atoms(frame)
    _has_atomic_lattice_metadata(atoms.system_data) || return set_pbc(atoms, pbc)
    return _atomic_config(frame, atoms)
end

# ExtXYZ prefers Z over species when a file supplies both columns.
function _atomic_config(frame, atoms=Atoms(frame))
    # ExtXYZ merges metadata into the system and can overwrite the native PBC.
    haskey(frame, "pbc") && Tuple(frame["pbc"]) == periodicity(atoms) ||
        throw(ArgumentError("Missing or conflicting AtomicLattice periodicity"))
    arrays = frame["arrays"]
    if haskey(arrays, "species") && haskey(arrays, "Z")
        string.(atoms.atom_data.atomic_symbol) == arrays["species"] ||
            throw(ArgumentError("AtomicLattice species disagree with atomic numbers"))
    end
    return set_pbc(atoms, collect(periodicity(atoms)))
end

const _ATOMIC_REQUIRED_FIELDS = (
    :freebird_walker, :atomic_lattice_schema, :lattice_atom, :adsorbate_atoms,
    :supercell_dimensions, :lattice_constant, :lattice_periodicity, :num_nearest_neighbors,
    :type_of_sites, :adsorbate_height, :lattice_geometry, :ase_surface, :image_multiplicity,
    :site_geometry_fingerprint, :component_occupations, :energy_convention, :energy, :iter)

# ExtXYZ can wrap integers and discard duplicate keys. Inspect the original
# tokens, keeping quoted keys and structured values (including notes) intact.
function _header_fields(header)
    pattern = r"""
        (?:^|\s) ("[^"]+"|'[^']+'|[^\s=]+) \s*=\s*
        ((?<double>"(?:\\.|[^"\\])*")|
         \{(?:(?&double)|\\.|[^}\\"])*\}|
         (?<array>\[(?:(?&double)|(?&array)|[^\[\]"])*\])|\S+)
    """x
    delimiters = ('"', '\'', '{', '}', '[', ']')
    return ((strip(m[1], delimiters), strip(m[2], delimiters))
            for m in eachmatch(pattern, header))
end

function _has_atomic_header(header, io=nothing)
    occursin("freebird_walker", header) || occursin("atomic_lattice_schema", header) ||
        return false
    # Use the same metadata as read_walkers when the first frame is readable.
    if io !== nothing
        try
            frames = ExtXYZ.read_frames(seekstart(io), 1:1)
            isempty(frames) || return _has_atomic_lattice_metadata(only(frames)["info"], string)
        catch err
            # ExtXYZ can fail in its reader task on a malformed cell.
            err isa TaskFailedException || rethrow()
        end
    end

    # Check the raw header of a damaged frame, ignoring markers in plain XYZ comments.
    fields = Dict(_header_fields(header))
    if !occursin(r"""^\s*(?:"[^"]+"|'[^']+'|[^\s=]+)\s*=""", header)
        delete!(fields, "freebird_walker")
    end
    return _has_atomic_lattice_metadata(fields, string)
end

function _check_atomic_frame(io, frame; single=false)
    count = readline(io)
    header = readline(io)
    info = frame["info"]
    tryparse(Int32, strip(count)) == frame["N_atoms"] ||
        throw(ArgumentError("Invalid AtomicLattice atom count"))

    integer_fields = ("iter", "num_nearest_neighbors", "atomic_lattice_schema", "image_multiplicity")
    seen = Set{String}()
    numbers = get(frame["arrays"], "Z", nothing)
    z_column = 0
    for (key, raw) in _header_fields(header)
        # Leave unrelated annotations to ExtXYZ.
        Symbol(key) in _ATOMIC_REQUIRED_FIELDS ||
            key in ("energy_f64", "lattice_constant_c", "Lattice", "Properties",
                    "pbc", "periodicity", "cell_vectors") || continue
        key in seen && throw(ArgumentError("Duplicate AtomicLattice field $key"))
        push!(seen, key)
        value = get(info, key, nothing)
        if key == "Properties" && numbers !== nothing
            # Older writers included Z. Each property declares name:type:width.
            fields = split(raw, ':')
            z = findfirst(==("Z"), fields)
            z === nothing && throw(ArgumentError("Missing AtomicLattice Z column"))
            z_column = 1 + sum(parse.(Int, fields[3:3:z-1]))
        elseif key == "image_multiplicity"
            lowercase(raw) in ("0", "1", "t", "f", "true", "false") ||
                throw(ArgumentError("Invalid AtomicLattice image_multiplicity"))
        elseif key in integer_fields || value isa Int32
            tryparse(Int32, raw) == value ||
                throw(ArgumentError("Invalid AtomicLattice integer field $key"))
        elseif value isa Vector{Int32}
            tokens = split(raw, r"[,\s]+"; keepempty=false)
            tryparse.(Int32, tokens) == value ||
                throw(ArgumentError("Invalid AtomicLattice integer array $key"))
        end
    end
    all(in(seen), integer_fields) || throw(ArgumentError("Missing AtomicLattice integer field"))

    single && numbers === nothing && return
    for i in 1:frame["N_atoms"]
        row = readline(io)
        numbers === nothing && continue
        values = split(row)
        1 <= z_column <= length(values) && tryparse(Int32, values[z_column]) == numbers[i] ||
            throw(ArgumentError("Invalid AtomicLattice atomic number at atom $i"))
    end
end

# ExtXYZ can stop at a malformed frame without throwing, including frame one.
function _check_atomic_frames(filename, frames; single=false)
    isempty(frames) || any(f -> _has_atomic_lattice_metadata(f["info"], string), frames) || return
    open(filename) do io
        if isempty(frames)
            _trajectory_storage_kind(io) === :atomic_lattice_extxyz &&
                throw(ArgumentError("Cannot read the first AtomicLattice frame"))
            return
        end
        for frame in frames
            if _has_atomic_lattice_metadata(frame["info"], string)
                _check_atomic_frame(io, frame; single)
            else
                for _ in 1:(frame["N_atoms"] + 2)
                    readline(io)
                end
            end
            single && return
        end
        eof(io) || throw(ArgumentError("Incomplete or malformed AtomicLattice trajectory"))
    end
end

_split_metadata(value::Union{AbstractVector,Tuple}) = string.(value)
_split_metadata(value) = isempty(string(value)) ? String[] : String.(split(string(value), ','))

# Preserve geometry and energy ordering when extXYZ tools round numeric fields.
_encode_atomic_scalar(value::Float64) = "f64=" * repr(value)
_decode_atomic_scalar(value::Real) = Float64(value)
function _decode_atomic_scalar(value::AbstractString)
    startswith(value, "f64=") || throw(ArgumentError(
        "AtomicLattice scalars must be numeric or f64-prefixed text"))
    return parse(Float64, value[5:end])
end

function _atomic_frame_energy(data, schema)
    energy = data[:energy]
    energy isa Real && !(energy isa Bool) && isfinite(energy) ||
        throw(ArgumentError("AtomicLattice energy must be finite and numeric"))
    schema == 1 && return Float64(energy)

    encoded = data[:energy_f64]
    encoded isa AbstractString ||
        throw(ArgumentError("AtomicLattice schema 2 requires energy_f64 text"))
    exact = _decode_atomic_scalar(encoded)
    # Earlier writers rounded the standard energy field to eight decimal places.
    isfinite(exact) && abs(exact - energy) <= 5e-9 + eps(exact) ||
        throw(ArgumentError("AtomicLattice energy_f64 is nonfinite or disagrees with energy"))
    return exact
end

# ExtXYZ treats the standalone element symbol F as a Boolean token. Prefix
# chemical-symbol metadata so every element is preserved as text.
_encode_atomic_symbols(symbols) = "symbols=" * join(symbols, ',')
_decode_atomic_symbols(value::Bool) = [value ? "T" : "F"]
function _decode_atomic_symbols(value)
    if value isa AbstractString && startswith(value, "symbols=")
        return _split_metadata(value[9:end])
    end
    return _split_metadata(value)
end

# The checksum lets us verify that ASE rebuilt the same sites in the same order.
function _atomic_site_geometry_fingerprint(lattice::AtomicLattice)
    state = UInt64(0xcbf29ce484222325)
    function mix_word(state::UInt64, word::UInt64)
        for shift in 0:8:56
            state = (state ⊻ ((word >> shift) & 0xff)) * UInt64(0x100000001b3)
        end
        return state
    end
    function mix_coordinate(state::UInt64, coordinate::Real)
        scaled = Float64(coordinate) * 1e10
        if isfinite(scaled) && -0x1p63 <= scaled < 0x1p63
            # Use fixed-point encoding for coordinates within the Int64 range.
            return mix_word(state, reinterpret(UInt64, round(Int64, scaled)))
        end
        # If the scaled coordinate does not fit in Int64, mark the overflow
        # and hash the rounded Float64 bits instead.
        state = mix_word(state, UInt64(0x6f766572666c6f77)) # "overflow"
        rounded = round(Float64(coordinate); digits=10)
        return mix_word(state, reinterpret(UInt64, rounded))
    end
    state = mix_word(state, UInt64(length(lattice.all_sites)))
    for (x, y) in lattice.all_sites
        # Ten decimal places are far below the site's physical tolerance but
        # avoid rejecting a trajectory for harmless last-bit ASE drift.
        state = mix_coordinate(state, x)
        state = mix_coordinate(state, y)
    end
    # The non-numeric prefix forces ExtXYZ to preserve the checksum as text.
    return "fnv64=" * string(state; base=16, pad=16)
end

_angstrom_values(vector) = Float64[ustrip(u"Å", value) for value in vector]

function _validate_atomic_serialized_frame(at::FlexibleSystem,
                                           lattice::AtomicLattice)
    expected = pyconvert(AbstractSystem, lattice.ase_lattice)
    length(at) == length(expected) || throw(ArgumentError(
        "AtomicLattice trajectory contains $(length(at)) atoms, but its " *
        "metadata reconstructs $(length(expected))"))
    stored_periodicity = haskey(at.data, :periodicity) ?
        Tuple(at.data[:periodicity]) : periodicity(at)
    stored_periodicity == periodicity(expected) || throw(ArgumentError(
        "AtomicLattice trajectory periodicity disagrees with its metadata"))
    for (stored_vector, expected_vector) in
        zip(cell_vectors(at), cell_vectors(expected))
        isapprox(_angstrom_values(stored_vector),
                 _angstrom_values(expected_vector); rtol=1e-10, atol=1e-8) ||
            throw(ArgumentError(
                "AtomicLattice trajectory cell disagrees with its metadata"))
    end
    for (stored_atom, expected_atom) in zip(at.particles, expected.particles)
        atomic_symbol(stored_atom) == atomic_symbol(expected_atom) ||
            throw(ArgumentError(
                "AtomicLattice trajectory atom ordering or species disagrees " *
                "with its metadata"))
        isapprox(_angstrom_values(position(stored_atom)),
                 _angstrom_values(position(expected_atom));
                 rtol=1e-10, atol=1e-8) || throw(ArgumentError(
            "AtomicLattice trajectory atom positions disagree with its metadata"))
    end
    return nothing
end

function convert_system_to_atomic_lattice_walker(at::FlexibleSystem, resume::Bool)
    data = at.data
    missing_keys = filter(k -> !haskey(data, k), _ATOMIC_REQUIRED_FIELDS)
    isempty(missing_keys) || throw(ArgumentError(
        "AtomicLattice trajectory is missing metadata: $(join(missing_keys, ", "))"))
    schema = Int(data[:atomic_lattice_schema])
    schema in (1, 2) || throw(ArgumentError(
        "unsupported AtomicLattice trajectory schema $schema; expected 1 or 2"))
    (schema == 2) == haskey(data, :energy_f64) || throw(ArgumentError(
        "AtomicLattice energy metadata disagrees with its schema"))
    string(data[:freebird_walker]) == "AtomicLattice" || throw(ArgumentError(
        "AtomicLattice trajectory has invalid freebird_walker metadata; " *
        "expected 'AtomicLattice'"))
    convention = string(data[:energy_convention])
    convention == "bare_E_v1" || throw(ArgumentError(
        "unsupported AtomicLattice energy convention '$convention'; " *
        "expected 'bare_E_v1'"))

    energy = resume ? _atomic_frame_energy(data, schema) * u"eV" : 0.0u"eV"
    adsorbates = _decode_atomic_symbols(data[:adsorbate_atoms])
    site_types = _split_metadata(data[:type_of_sites])
    dims = Tuple(parse.(Int, _split_metadata(data[:supercell_dimensions])))
    pbc = Tuple(Bool(parse(Int, x)) for x in _split_metadata(data[:lattice_periodicity]))
    length(dims) == 3 || throw(ArgumentError("supercell_dimensions must contain three integers"))
    length(pbc) == 3 || throw(ArgumentError("lattice_periodicity must contain three booleans"))
    all(>(0), dims) || throw(ArgumentError(
        "supercell_dimensions must contain positive integers"))
    # Every supported elemental builder supplies nx*ny*nz substrate atoms.
    # Reject impossible metadata before asking ASE to allocate that slab.
    substrate_count = try
        foldl(Base.Checked.checked_mul, dims; init=1)
    catch error
        error isa OverflowError || rethrow()
        throw(ArgumentError("trajectory supercell_dimensions overflow the substrate count"))
    end
    substrate_count <= length(at) || throw(ArgumentError(
        "trajectory dimensions require $substrate_count substrate atoms, " *
        "but the stored frame contains only $(length(at)) atoms"))

    surface = AbstractWalkers._atomic_surface(string(data[:ase_surface]))
    geometry = AbstractWalkers._ATOMIC_SURFACE_GEOMETRIES[surface]
    string(data[:lattice_geometry]) == string(nameof(geometry)) ||
        throw(ArgumentError("lattice geometry disagrees with surface"))
    raw_multiplicity = data[:image_multiplicity]
    image_multiplicity = raw_multiplicity isa Bool ? raw_multiplicity :
        Bool(parse(Int, string(raw_multiplicity)))
    lattice_type = AtomicLattice{length(adsorbates),geometry}
    lattice_constant_c = haskey(data, :lattice_constant_c) ?
        _decode_atomic_scalar(data[:lattice_constant_c]) : nothing
    masks = map(split(string(data[:component_occupations]), ';')) do raw
        bits = startswith(raw, "bits=") ? raw[6:end] : raw
        all(c -> c == '0' || c == '1', bits) || throw(ArgumentError(
            "component occupation masks must contain only zeroes and ones"))
        return [c == '1' for c in bits]
    end
    lattice = lattice_type(
        lattice_atom=only(_decode_atomic_symbols(data[:lattice_atom])),
        surface=surface,
        supercell_dimensions=dims,
        lattice_constant=_decode_atomic_scalar(data[:lattice_constant]),
        lattice_constant_c=lattice_constant_c,
        periodicity=pbc,
        adsorbate_atoms=adsorbates,
        components=masks,
        num_nearest_neighbors=Int(data[:num_nearest_neighbors]),
        image_multiplicity=image_multiplicity,
        type_of_sites=site_types,
        adsorbate_height=_decode_atomic_scalar(data[:adsorbate_height]))
    expected = string(data[:site_geometry_fingerprint])
    actual = _atomic_site_geometry_fingerprint(lattice)
    expected == actual || throw(ArgumentError(
        "AtomicLattice trajectory adsorption-site geometry does not match " *
        "the sites generated by the current ASE version"))

    _validate_atomic_serialized_frame(at, lattice)

    counter = data[:iter]
    counter isa Integer && !(counter isa Bool) && typemin(Int32) <= counter <= typemax(Int32) ||
        throw(ArgumentError("AtomicLattice iteration must be an ExtXYZ integer"))
    iter = resume ? max(Int(counter), 0) : 0
    return LatticeWalker(lattice; energy=energy, iter=iter)
end

function _atomic_frame(at::LatticeWalker{C}) where C
    lattice = at.configuration
    lattice isa AtomicLattice{C} || throw(ArgumentError(
        "expected an AtomicLattice{$C} configuration for atomic-system output"))
    isfinite(at.energy.val) || throw(ArgumentError("AtomicLattice energy must be finite"))
    typemin(Int32) <= at.iter <= typemax(Int32) || throw(ArgumentError(
        "iteration $(at.iter) exceeds the ExtXYZ Int32 range"))
    sync_ase_lattice!(lattice)
    config = pyconvert(AbstractSystem, lattice.ase_lattice)
    geometry = string(nameof(typeof(lattice).parameters[2]))
    # Keep the numeric energy for external readers and its exact value for restarts.
    metadata = (;
        atomic_lattice_schema=2,
        energy=at.energy.val,
        energy_f64=_encode_atomic_scalar(at.energy.val),
        iter=at.iter,
        energy_convention="bare_E_v1",
        freebird_walker="AtomicLattice",
        lattice_geometry=geometry,
        lattice_atom=_encode_atomic_symbols((lattice.lattice_atom,)),
        ase_surface=string(lattice.surface),
        adsorbate_atoms=_encode_atomic_symbols(lattice.adsorbate_atoms),
        supercell_dimensions=join(lattice.supercell_dimensions, ','),
        lattice_constant=_encode_atomic_scalar(lattice.lattice_constant),
        lattice_periodicity=join(Int.(lattice.periodicity), ','),
        num_nearest_neighbors=lattice.num_nearest_neighbors,
        image_multiplicity=Int(lattice.image_multiplicity),
        type_of_sites=join(lattice.type_of_sites, ','),
        adsorbate_height=_encode_atomic_scalar(lattice.adsorbate_height),
        site_geometry_fingerprint=_atomic_site_geometry_fingerprint(lattice),
        # The non-numeric prefix prevents ExtXYZ from parsing a long bit mask
        # as a fixed-width integer (and overflowing for realistic lattices).
        component_occupations=join(
            ("bits=" * join(Int.(component)) for component in lattice.components), ';'))
    if lattice.lattice_constant_c !== nothing
        metadata = merge(metadata, (lattice_constant_c=
            _encode_atomic_scalar(lattice.lattice_constant_c),))
    end
    return config, metadata
end

function _trajectory_storage_kind(filename::String)
    (!isfile(filename) || filesize(filename) == 0) && return nothing
    try
        return open(_trajectory_storage_kind, filename)
    catch err
        # Ordinary writers can append to write-only files. Atomic appends
        # require a readable checkpoint so the last frame can be validated.
        err isa SystemError && err.errnum == Base.Libc.EACCES || rethrow()
        return :unreadable
    end
end

function _trajectory_storage_kind(io::IO)
    # A missing count or a leading blank must not hide a damaged checkpoint.
    first_line = readline(io)
    while isempty(strip(first_line)) && !eof(io)
        first_line = readline(io)
    end
    _has_atomic_header(first_line) && return :atomic_lattice_extxyz
    startswith(first_line, "iter,energy,configuration") && return :lattice_csv
    count = tryparse(Int, strip(first_line))
    header = readline(io)
    stream = count !== nothing && 0 < count <= typemax(Int32) ? io : nothing
    _has_atomic_header(header, stream) && return :atomic_lattice_extxyz
    return count === nothing ? :unknown : :atom_extxyz
end

function _require_append_storage(filename::String, expected::Symbol)
    existing = _trajectory_storage_kind(filename)
    expected !== :atomic_lattice_extxyz && existing !== :atomic_lattice_extxyz &&
        return nothing
    (existing === nothing || existing === expected) && return nothing
    throw(ArgumentError(
        "cannot append $expected data to '$filename', which contains $existing data"))
end

# Locate the last frame without rescanning an entire trajectory at each append.
function _validate_atomic_append(filename, walker::LatticeWalker{C}) where C
    return open(filename) do io
        something(tryparse(Int32, strip(readline(io))), 0) > 0 ||
            throw(ArgumentError("Invalid first AtomicLattice atom count"))
        seekstart(io)
        offset = filesize(io)
        separator = ""
        for (i, line) in enumerate(Iterators.reverse(eachline(io; keep=true)))
            i == 1 && !endswith(line, '\n') && (separator = "\n")
            offset -= sizeof(line)
            count = tryparse(Int, strip(line))
            count === nothing && continue
            count > 0 && count == i - 2 || break

            frame = ExtXYZ.read_frame(seek(io, offset))
            _check_atomic_frame(seek(io, offset), frame; single=true)
            previous = convert_system_to_atomic_lattice_walker(
                _atomic_config(frame), true)
            previous isa LatticeWalker{C} || throw(ArgumentError(
                "Cannot append AtomicLattice walkers with different component counts"))
            return separator
        end
        throw(ArgumentError("Cannot append to an incomplete AtomicLattice trajectory"))
    end
end

function _append_atomic_frames(io, path, separator)
    original_size = position(seekend(io))
    expected_size = original_size + sizeof(separator) + filesize(path)
    try
        write(io, separator)
        open(input -> write(io, input), path)
        flush(io)
        position(seekend(io)) == expected_size || error("Incomplete AtomicLattice checkpoint append")
    catch
        truncate(io, original_size)
        rethrow()
    end
end

_is_xyz_path(filename) = lowercase(splitext(filename)[2]) in (".xyz", ".extxyz")

function _write_atomic_walkers(filename, walkers, append)
    _is_xyz_path(filename) || throw(ArgumentError(
        "AtomicLattice checkpoints require an .extxyz or .xyz file"))
    if islink(filename)
        isfile(filename) || throw(ArgumentError(
            "checkpoint link '$filename' must point to an existing file"))
        filename = realpath(filename)
    end
    append && _require_append_storage(filename, :atomic_lattice_extxyz)
    # Serialize the complete batch before touching the previous checkpoint.
    mktempdir(dirname(abspath(filename))) do dir
        path = joinpath(dir, basename(filename))
        # Stream the fixed schema directly. Long masks and large energies can
        # overflow the native ExtXYZ formatter.
        open(path, "w") do io
            for walker in walkers
                config, metadata = _atomic_frame(walker)
                cell = join(Iterators.flatten(_angstrom_values.(cell_vectors(config))), ' ')
                pbc = join((p ? 'T' : 'F' for p in periodicity(config)), ' ')
                println(io, length(config))
                print(io, "Lattice=\"$cell\" Properties=species:S:1:pos:R:3 pbc=\"$pbc\"")
                for (key, value) in pairs(metadata)
                    print(io, ' ', key, '=', repr(value))
                end
                println(io)
                for atom in config
                    x, y, z = ustrip.(u"Å", position(atom))
                    println(io, atomic_symbol(atom), ' ', x, ' ', y, ' ', z)
                end
            end
        end
        if append && isfile(filename) && filesize(filename) > 0
            separator = _validate_atomic_append(filename, first(walkers))
            open(filename, "a") do io
                _append_atomic_frames(io, path, separator)
            end
        else
            if isfile(filename)
                # Check write access without truncating the previous checkpoint.
                mode = open(filemode, filename; write=true, create=false, truncate=false)
                chmod(path, mode & 0o777)
            end
            Base.Filesystem.rename(path, filename)
        end
    end
    return nothing
end
