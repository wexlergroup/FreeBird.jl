@testset "AtomicLattice interface" begin
    @testset "component parameter" begin
        for C in (Int32(1), UInt64(2), true, 1.0, 0, -1)
            C isa Int && C > 0 && continue
            @test_throws ArgumentError AtomicLattice{C,SquareLattice}(
                lattice_atom="Pd", supercell_dimensions=(2, 2, 1),
                lattice_constant=3.947, periodicity=(true, true, false),
                adsorbate_atoms=C == 2 ? ["O", "H"] : ["O"],
                components=C == 2 ? [0, 0] : [0],
                num_nearest_neighbors=0, type_of_sites=["hollow"])
        end
        for C in (1, 2)
            counts = Int16[c == 1 ? 1 : 0 for c in 1:C]
            lattice = AtomicLattice{C,SquareLattice}(
                lattice_atom="Pd", supercell_dimensions=(2, 2, 1),
                lattice_constant=3.947, periodicity=(true, true, false),
                adsorbate_atoms=C == 1 ? ["O"] : ["O", "H"],
                components=counts, num_nearest_neighbors=0,
                type_of_sites=["hollow"])
            @test AbstractWalkers.num_lattice_components(lattice) === C
            @test occupied_site_count(lattice) == counts
            @test length(FreeBird.SamplingSchemes.enumerate_lattices(lattice)) == 4
        end
    end

    multispecies = AtomicLattice{2,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O", "H"], coverage=0.25,
        num_nearest_neighbors=2, type_of_sites=["hollow"])
    @test AbstractWalkers.num_lattice_components(multispecies) == 2
    @test sum(sum, multispecies.components) == 4
    @test all(sum(component[i] for component in multispecies.components) <= 1
              for i in 1:num_sites(multispecies))
    @test occupied_site_count(multispecies) == [2, 2]
    symbols = FreeBird.AbstractWalkers.pyconvert(
        Vector{String}, multispecies.ase_lattice.get_chemical_symbols())
    @test symbols[end-3:end] == ["O", "O", "H", "H"]
    positions = FreeBird.AbstractWalkers.pyconvert(
        Matrix{Float64}, multispecies.ase_lattice.get_positions())
    sites = vcat(occupied_indices(multispecies, 1), occupied_indices(multispecies, 2))
    @test positions[end-3:end, 1:2] ≈ multispecies.lattice_positions[sites, 1:2]
    @test all(==(multispecies.adsorbate_height), positions[end-3:end, 3])

    specified = AtomicLattice{2,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O", "H"], coverage=0.9, components=[1, 3],
        num_nearest_neighbors=2, type_of_sites=["hollow"])
    @test occupied_site_count(specified) == [1, 3]
    @test coverage(specified) == 0.25
    @test_throws ArgumentError AtomicLattice{2,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O", "H"], components=[typemax(Int), 1],
        num_nearest_neighbors=0, type_of_sites=["hollow"])
    bit_mask = falses(16)
    bit_mask[[2, 7]] .= true
    from_bitvector = AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O"], components=[bit_mask],
        num_nearest_neighbors=0, type_of_sites=["hollow"])
    @test from_bitvector.components == [Vector{Bool}(bit_mask)]

    @testset "multi-species occupancy and moves" begin
        exclusive = deepcopy(multispecies)
        occupied_by_one = first(occupied_indices(exclusive, 1))
        set_occupied!(exclusive, occupied_by_one, true, 2)
        @test !is_occupied(exclusive, occupied_by_one, 1)
        @test is_occupied(exclusive, occupied_by_one, 2)

        null_swap = deepcopy(multispecies)
        sync_ase_lattice!(null_swap)
        site_states = [Tuple(component[site] for component in
                             null_swap.components)
                       for site in 1:num_sites(null_swap)]
        a = first(eachindex(site_states))
        b = findnext(==(site_states[a]), site_states, a + 1)
        @test b !== nothing
        frame = null_swap.ase_lattice
        swap_sites!(null_swap, a, something(b))
        set_occupied!(null_swap, a, is_occupied(null_swap, a))
        @test AbstractWalkers.pyis(sync_ase_lattice!(null_swap).ase_lattice, frame)

        randomized = deepcopy(multispecies)
        expected_counts = occupied_site_count(randomized)
        generate_random_new_lattice_sample!(randomized)
        @test occupied_site_count(randomized) == expected_counts
        @test all(sum(component[i] for component in randomized.components) <= 1
                  for i in 1:num_sites(randomized))
        for _ in 1:50
            lattice_random_walk!(randomized)
        end
        @test occupied_site_count(randomized) == expected_counts
        @test all(sum(component[i] for component in randomized.components) <= 1
                  for i in 1:num_sites(randomized))

        contact = lattice_biased_sites(randomized; predicate=:contact)
        cavity = lattice_biased_sites(randomized; predicate=:cavity)
        global_empty = [i for i in 1:num_sites(randomized)
                        if all(!component[i] for component in randomized.components)]
        @test sort(vcat(contact, cavity)) == global_empty

        insertion = deepcopy(multispecies)
        before_insert = occupied_site_count(insertion)
        success, _, inserted_site = lattice_insert_particle!(insertion, 2)
        @test success
        @test is_occupied(insertion, inserted_site, 2)
        @test occupied_site_count(insertion) == before_insert + [0, 1]
        success, _, _ = lattice_delete_particle!(insertion, 2)
        @test success
        @test occupied_site_count(insertion) == before_insert

        full = deepcopy(multispecies)
        random_microstate!(full; p=1.0)
        full_components = deepcopy(full.components)
        success, returned, inserted_site = lattice_insert_particle!(full, 1)
        @test !success
        @test returned === full
        @test inserted_site == 0
        @test full.components == full_components

        empty_component = deepcopy(multispecies)
        fill!(empty_component.components[2], false)
        empty_components = deepcopy(empty_component.components)
        success, returned, deleted_site = lattice_delete_particle!(empty_component, 2)
        @test !success
        @test returned === empty_component
        @test deleted_site == 0
        @test empty_component.components == empty_components

        microstate = deepcopy(multispecies)
        random_microstate!(microstate; p=1.0)
        @test sum(sum, microstate.components) == num_sites(microstate)
        @test all(sum(component[i] for component in microstate.components) == 1
                  for i in 1:num_sites(microstate))

        cluster = deepcopy(multispecies)
        cluster_before = deepcopy(cluster.components)
        cluster_counts = occupied_site_count(cluster)
        pairs = Tuple{Int,Int}[]
        geometric_cluster_swap!(cluster, 0.4; record=pairs)
        @test occupied_site_count(cluster) == cluster_counts
        @test all(sum(component[i] for component in cluster.components) <= 1
                  for i in 1:num_sites(cluster))
        FreeBird.MonteCarloMoves._apply_cluster_pairs!(cluster, pairs)
        @test cluster.components == cluster_before
    end

    @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O"], coverage=1.01,
        num_nearest_neighbors=2, type_of_sites=["hollow"])
    @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O"], coverage=0.25,
        num_nearest_neighbors=2, type_of_sites=["typo"])

    periodic = AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["O"], coverage=0.25,
        num_nearest_neighbors=2, type_of_sites=["hollow"])
    finite = AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(4, 4, 1),
        lattice_constant=3.947, periodicity=(false, false, false),
        adsorbate_atoms=["O"], coverage=0.25,
        num_nearest_neighbors=2, type_of_sites=["hollow"])

    @test num_sites(periodic) == 16
    @test num_sites(finite) == 9
    @test endswith(sprint(show, periodic), "\n")
    @test AbstractWalkers.num_lattice_components(periodic) == 1
    @test n_occupied(periodic) == sum(periodic.components[1])
    @test occupied_indices(periodic) == findall(periodic.components[1])

    sync_ase_lattice!(periodic)
    before = copy(periodic.components[1])
    sites_before = copy(periodic.all_sites)
    lattice_random_walk!(periodic)
    @test sum(periodic.components[1]) == sum(before)
    @test periodic.all_sites == sites_before

    # Undoing a swap restores the cached frame without rebuilding it.
    frame = sync_ase_lattice!(periodic).ase_lattice
    before = copy(periodic.components[1])
    a = findfirst(before)
    b = findfirst(!, before)
    swap_sites!(periodic, a, b)
    @test count(periodic.components[1] .!= before) == 2
    swap_sites!(periodic, a, b)
    @test AbstractWalkers.pyis(sync_ase_lattice!(periodic).ase_lattice, frame)
    @test_throws BoundsError swap_sites!(periodic, 17, 17)

    swap_sites!(periodic, a, b)
    sync_ase_lattice!(periodic)
    @test !AbstractWalkers.pyis(periodic.ase_lattice, frame)
    @test periodic.synced_components == periodic.components
    FreeBird.AbstractWalkers._ensure_atomic_reflection_row!(periodic, 1)
    @test !isempty(periodic.reflection_row)

    directly_mutated = deepcopy(periodic)
    sync_ase_lattice!(directly_mutated)
    atoms_before = length(directly_mutated.ase_lattice)
    mask = directly_mutated.components[1]
    mask[findfirst(!, mask)] = true
    @test length(directly_mutated.ase_lattice) == atoms_before
    sync_ase_lattice!(directly_mutated)
    @test length(directly_mutated.ase_lattice) == atoms_before + 1

    invalid = deepcopy(multispecies)
    invalid.components[2] .= invalid.components[1]
    @test_throws ArgumentError sync_ase_lattice!(invalid)
    push!(invalid.components, falses(num_sites(invalid)))
    @test_throws DimensionMismatch sync_ase_lattice!(invalid)

    invalid_geometry = deepcopy(periodic)
    invalid_geometry.all_sites[1] = (123.0, 456.0)
    @test_throws ArgumentError sync_ase_lattice!(invalid_geometry)
    invalid_periodicity = deepcopy(periodic)
    invalid_periodicity.periodicity = (false, true, false)
    @test_throws ArgumentError sync_ase_lattice!(invalid_periodicity)
    invalid_neighbors = deepcopy(periodic)
    push!(invalid_neighbors.neighbors[1][1], 1)
    @test_throws ArgumentError sync_ase_lattice!(invalid_neighbors)
    invalid_cache = deepcopy(periodic)
    cache_positions = FreeBird.AbstractWalkers.pyconvert(
        Matrix{Float64}, invalid_cache.ase_lattice.get_positions())
    cache_positions[1, 3] += 0.25
    invalid_cache.ase_lattice.set_positions(cache_positions)
    @test_throws ArgumentError sync_ase_lattice!(invalid_cache)
    @test_throws ArgumentError nn_distance(invalid_cache)
    @test_throws ArgumentError FreeBird.AbstractWalkers._ensure_atomic_reflection_row!(
        invalid_cache, 1)
    @test_throws ArgumentError FreeBird.AbstractWalkers._atomic_site_fractions(
        invalid_cache)
    @test_throws ArgumentError FreeBird.AbstractWalkers._motif_geometry(
        invalid_cache)

    @testset "ASE cache checks interior atoms of large slabs" begin
        large = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", supercell_dimensions=(16, 16, 4),
            lattice_constant=3.947, periodicity=(true, true, false),
            adsorbate_atoms=["O"], components=[0],
            num_nearest_neighbors=0, type_of_sites=["hollow"])
        moved = deepcopy(large)
        moved.ase_lattice.positions[1, 2] += 0.25
        @test_throws ArgumentError sync_ase_lattice!(moved)
        large.ase_lattice.numbers[1] = 78
        @test_throws ArgumentError sync_ase_lattice!(large)
    end

    invalid_charges = deepcopy(periodic)
    invalid_charges.ase_lattice.set_initial_charges(
        ones(length(invalid_charges.ase_lattice)))
    @test_throws ArgumentError sync_ase_lattice!(invalid_charges)

    displaced = deepcopy(periodic)
    displaced.ase_lattice.set_celldisp([0.0, 1.0, 3.0])
    @test_throws ArgumentError sync_ase_lattice!(displaced)

    invalid_info = deepcopy(periodic)
    invalid_info.ase_lattice.info["calculator_input"] = "mutated"
    @test_throws ArgumentError sync_ase_lattice!(invalid_info)

    invalid_adsorption_cell = deepcopy(periodic)
    primitive_cell = FreeBird.AbstractWalkers.pyconvert(
        Matrix{Float64},
        invalid_adsorption_cell.ase_lattice.info["adsorbate_info"]["cell"])
    primitive_cell[1, 1] += 0.25
    invalid_adsorption_cell.ase_lattice.info["adsorbate_info"]["cell"] =
        primitive_cell
    @test_throws ArgumentError nn_distance(invalid_adsorption_cell)

    # A failed ASE rebuild must leave the previous slab intact for a retry.
    failed_sync = deepcopy(multispecies)
    cache_fingerprint = failed_sync.ase_cache_fingerprint
    cache_symbols = FreeBird.AbstractWalkers.pyconvert(
        Vector{String}, failed_sync.ase_lattice.get_chemical_symbols())
    cache_positions = FreeBird.AbstractWalkers.pyconvert(
        Matrix{Float64}, failed_sync.ase_lattice.get_positions())
    failed_sync.adsorbate_atoms[2] = "NotAnElement"
    @test_throws Exception sync_ase_lattice!(failed_sync)
    @test failed_sync.ase_cache_fingerprint == cache_fingerprint
    @test FreeBird.AbstractWalkers.pyconvert(
        Vector{String}, failed_sync.ase_lattice.get_chemical_symbols()) ==
        cache_symbols
    @test FreeBird.AbstractWalkers.pyconvert(
        Matrix{Float64}, failed_sync.ase_lattice.get_positions()) ==
        cache_positions
    failed_sync.adsorbate_atoms[2] = "N"
    @test_nowarn sync_ase_lattice!(failed_sync)
    corrected_symbols = FreeBird.AbstractWalkers.pyconvert(
        Vector{String}, failed_sync.ase_lattice.get_chemical_symbols())
    @test count(==("N"), corrected_symbols) == n_occupied(failed_sync, 2)

    @testset "failed first adsorption rebuild" begin
        ase_build = FreeBird.AbstractWalkers.pyimport("ase.build")
        add_adsorbate = ase_build.add_adsorbate
        namespace = FreeBird.AbstractWalkers.pydict()
        namespace["add_adsorbate"] = add_adsorbate
        FreeBird.AbstractWalkers.pyimport("builtins").exec("""
def fail_after_add(*args, **kwargs):
    add_adsorbate(*args, **kwargs)
    raise RuntimeError("failure after adsorption")
""", namespace)
        lattice = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            components=[0], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        frame = lattice.ase_lattice
        fingerprint = lattice.ase_cache_fingerprint
        set_occupied!(lattice, 1, true)
        try
            ase_build.add_adsorbate = namespace["fail_after_add"]
            @test_throws FreeBird.AbstractWalkers.PyException sync_ase_lattice!(lattice)
        finally
            ase_build.add_adsorbate = add_adsorbate
        end
        @test FreeBird.AbstractWalkers.pyis(lattice.ase_lattice, frame)
        @test lattice.ase_cache_fingerprint == fingerprint
        @test isnothing(FreeBird.AbstractWalkers._validate_atomic_ase_cache(lattice))
        @test is_occupied(lattice, 1)
        @test_nowarn sync_ase_lattice!(lattice)
        @test isnothing(FreeBird.AbstractWalkers._validate_atomic_ase_cache(lattice))
        @test FreeBird.AbstractWalkers.pyconvert(
            Vector{String}, lattice.ase_lattice.get_chemical_symbols()) ==
              vcat(fill("Pd", 4), ["O"])
    end

    multiple_orbits = AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", surface=:fcc100,
        supercell_dimensions=(4, 4, 1), lattice_constant=3.947,
        periodicity=(true, true, false), adsorbate_atoms=["O"],
        coverage=0.0, num_nearest_neighbors=1,
        type_of_sites=["ontop", "hollow"])
    @test_throws ArgumentError order_parameter_c2x2(multiple_orbits)
    @test_throws ArgumentError order_parameter_stripe(multiple_orbits)

    @testset "square-lattice observables and motifs" begin
        ordered = deepcopy(periodic)
        ordered.components[1] .= false
        spacing = nn_distance(ordered)
        xmin = minimum(first, ordered.all_sites)
        ymin = minimum(last, ordered.all_sites)
        for (site, (x, y)) in enumerate(ordered.all_sites)
            i = round(Int, (x - xmin) / spacing)
            j = round(Int, (y - ymin) / spacing)
            ordered.components[1][site] = iseven(i + j)
        end
        @test order_parameter_c2x2(ordered) ≈ 0.5 atol=1e-12
        @test bragg_amplitude(ordered, 2, 2) ≈
              order_parameter_c2x2(ordered) atol=1e-12
        @test order_parameter_stripe(ordered; period=2) ≈ 0.0 atol=1e-12
        @test_throws ArgumentError order_parameter_stripe(ordered; period=1)
        @test_throws ArgumentError order_parameter_stripe(ordered; period=3)

        first_distance = ordered.cutoff_radii[1] / (1 + 1e-8)
        pairs = enumerate_motif_embeddings(ordered, [first_distance])
        expected_pairs = sum(length(ordered.neighbors[i][1])
                             for i in 1:num_sites(ordered)) ÷ 2
        @test length(pairs) == expected_pairs
    end

    @testset "independent replicated walkers" begin
        replicas = replicate_walkers(periodic, 3)
        @test length(replicas) == 3
        @test all(w -> w.configuration isa AtomicLattice{1,SquareLattice},
                  replicas)
        @test all(w -> w.configuration.components == periodic.components,
                  replicas)
        first_replica = replicas[1].configuration
        set_occupied!(first_replica, findfirst(!, first_replica.components[1]), true)
        @test replicas[1].configuration.components !=
              replicas[2].configuration.components
        @test !FreeBird.AbstractWalkers.pyis(
            replicas[1].configuration.ase_lattice,
            replicas[2].configuration.ase_lattice)
    end

    @testset "deepcopy owns its ASE cache" begin
        copied = deepcopy(periodic)
        @test copied.components == periodic.components
        @test copied.components !== periodic.components
        @test copied.components[1] !== periodic.components[1]
        @test !FreeBird.AbstractWalkers.pyis(
            copied.ase_lattice, periodic.ase_lattice)

        original_atom_count = FreeBird.AbstractWalkers.pyconvert(
            Int, periodic.ase_lattice.__len__())
        copied.ase_lattice.pop()
        @test FreeBird.AbstractWalkers.pyconvert(
            Int, periodic.ase_lattice.__len__()) == original_atom_count

        set_occupied!(periodic, findfirst(!, periodic.components[1]), true)
        pending = deepcopy(periodic)
        @test length(pending.ase_lattice) == original_atom_count
        sync_ase_lattice!(pending)
        @test length(pending.ase_lattice) == original_atom_count + 1
        @test length(periodic.ase_lattice) == original_atom_count
        @test pending.components == periodic.components
    end

    walker = LatticeWalker(periodic)
    @test walker isa LatticeWalker{1}
    @test !isempty(sprint(show, walker))
    @test !isempty(sprint(show, [walker]))
end
