@testset "AtomicLattice geometry" begin
    @testset "ASE surface builders" begin
        cases = [
            (:fcc110, GenericLattice,    "Pd", (4, 4, 2), "hollow",     16),
            (:fcc111, TriangularLattice, "Pd", (4, 4, 2), "fcc",        16),
            (:fcc211, GenericLattice,    "Pd", (6, 4, 3), "step_edge_ontop", 8),
            (:bcc100, SquareLattice,     "Fe", (4, 4, 2), "bridge",     32),
            (:bcc110, GenericLattice,    "Fe", (4, 4, 2), "shortbridge",32),
            (:bcc111, TriangularLattice, "Fe", (4, 4, 3), "hollow",     16),
            (:hcp0001, TriangularLattice,"Ti", (4, 4, 2), "hcp",        16),
            (:hcp10m10, GenericLattice,  "Ti", (4, 4, 2), "ontop",       8),
            (:diamond100, SquareLattice, "C",  (4, 4, 4), "ontop",      16),
            (:diamond111, TriangularLattice,"C",(4, 4, 6), "ontop",     16),
        ]
        for (surface, geometry, atom, dims, site, expected_sites) in cases
            lattice_type = AtomicLattice{1,geometry}
            lattice = lattice_type(
                lattice_atom=atom, surface=surface,
                supercell_dimensions=dims, lattice_constant=4.0,
                periodicity=(true, true, false), adsorbate_atoms=["H"],
                coverage=0.25, num_nearest_neighbors=1,
                type_of_sites=[site])
            @test lattice.surface == surface
            @test num_sites(lattice) == expected_sites
            @test n_occupied(lattice) == round(Int, 0.25 * expected_sites)
            if surface == :fcc211
                @test nn_distance(lattice) ≈ 4.0 / sqrt(2) atol=1e-10
            else
                @test nn_distance(lattice) > 0
            end
            @test isempty(lattice.reflection_row)
            count_before = n_occupied(lattice)
            geometric_cluster_swap!(lattice, 0.35)
            @test sort(lattice.reflection_row) == collect(1:expected_sites)
            @test lattice.reflection_pivot in 1:expected_sites
            @test n_occupied(lattice) == count_before
        end

        # Count sites per surface cell, including all bridge orientations.
        family_cases = [
            (:fcc110, GenericLattice, "Pd", (2, 3, 2),
             [("hollow", 1), ("longbridge", 1), ("ontop", 1), ("shortbridge", 1)]),
            (:fcc111, TriangularLattice, "Pd", (2, 3, 2),
             [("bridge", 3), ("fcc", 1), ("hcp", 1), ("ontop", 1)]),
            (:bcc100, SquareLattice, "Fe", (2, 3, 2),
             [("bridge", 2), ("hollow", 1), ("ontop", 1)]),
            (:bcc110, GenericLattice, "Fe", (2, 3, 2),
             [("hollow", 2), ("longbridge", 1), ("ontop", 1), ("shortbridge", 2)]),
            (:bcc111, TriangularLattice, "Fe", (2, 3, 3),
             [("hollow", 1), ("ontop", 1)]),
            (:hcp0001, TriangularLattice, "Ti", (2, 3, 2),
             [("bridge", 3), ("fcc", 1), ("hcp", 1), ("ontop", 1)]),
            (:hcp10m10, GenericLattice, "Ti", (2, 4, 2), [("ontop", 1)]),
            (:diamond100, SquareLattice, "C", (2, 3, 4), [("ontop", 1)]),
            (:diamond111, TriangularLattice, "C", (2, 3, 6), [("ontop", 1)]),
        ]
        for (surface, geometry, atom, dims, families) in family_cases
            base_count = dims[1] * dims[2] ÷ (surface == :hcp10m10 ? 2 : 1)
            for (site, multiplicity) in families
                lattice = AtomicLattice{1,geometry}(
                    lattice_atom=atom, surface=surface,
                    supercell_dimensions=dims, lattice_constant=4.0,
                    periodicity=(true, true, false), adsorbate_atoms=["H"],
                    coverage=0.0, num_nearest_neighbors=0,
                    type_of_sites=[site])
                @test num_sites(lattice) == multiplicity * base_count
                @test length(unique(lattice.all_sites)) == num_sites(lattice)
            end
        end

        @testset "fcc(111) hollow registry" begin
            for (family, layer) in (("hcp", 2), ("fcc", 3))
                lattice = AtomicLattice{1,TriangularLattice}(
                    lattice_atom="Pd", surface=:fcc111,
                    supercell_dimensions=(3, 4, 4), lattice_constant=3.947,
                    periodicity=(true, true, false), adsorbate_atoms=["O"],
                    components=[0], num_nearest_neighbors=0, type_of_sites=[family])
                slab = lattice.ase_lattice
                cell = FreeBird.AbstractWalkers.pyconvert(Matrix{Float64}, slab.get_cell())
                atoms = FreeBird.AbstractWalkers.pyconvert(Matrix{Float64}, slab.get_positions())
                layers = sort(unique(atoms[:, 3]), rev=true)
                @test length(lattice.all_sites) == 12
                # Project the top three substrate layers without using ASE's site labels.
                for site in lattice.all_sites
                    matches = [k for k in 1:3 if any(
                        atom[3] == layers[k] &&
                        isapprox(atom[1:2] + i * cell[1, 1:2] + j * cell[2, 1:2],
                                 collect(site); atol=1e-7)
                        for atom in eachrow(atoms), i in -1:1, j in -1:1)]
                    @test matches == [layer]
                end
            end
        end

        @testset "bcc(110) bridge and hollow coordination" begin
            a = 2.87
            for (family, coordination, radius, spacing) in (
                    ("shortbridge", 2, a * sqrt(3) / 4, a / 2),
                    ("hollow", 3, 3a / sqrt(32), a / sqrt(8)))
                lattice = AtomicLattice{1,GenericLattice}(
                    lattice_atom="Fe", surface=:bcc110,
                    supercell_dimensions=(3, 4, 3), lattice_constant=a,
                    periodicity=(true, true, false), adsorbate_atoms=["H"],
                    coverage=0.0, num_nearest_neighbors=1, type_of_sites=[family])
                @test num_sites(lattice) == 24
                @test nn_distance(lattice) ≈ a * sqrt(3) / 2
                @test first(lattice.cutoff_radii) ≈ spacing rtol=1e-7
                if family == "hollow"
                    @test_throws ArgumentError geometric_cluster_swap!(lattice, 0.35)
                end
                # Tile the actual top layer, independently of ASE's site offsets.
                slab = lattice.ase_lattice
                cell = FreeBird.AbstractWalkers.pyconvert(Matrix{Float64}, slab.get_cell())
                atoms = FreeBird.AbstractWalkers.pyconvert(Matrix{Float64}, slab.get_positions())
                top = atoms[atoms[:, 3] .== maximum(atoms[:, 3]), 1:2]
                images = [r + i * cell[1, 1:2] + j * cell[2, 1:2]
                          for r in eachrow(top), i in -1:1, j in -1:1]
                for (x, y) in lattice.all_sites
                    distances = [hypot(x - r[1], y - r[2]) for r in images]
                    @test minimum(distances) ≈ radius
                    @test count(d -> isapprox(d, radius), distances) == coordination
                end
            end
        end

        @testset "ontop registry across substrate layers" begin
            top_cases = [
                (:fcc100, SquareLattice, "Pd", 3),
                (:fcc110, GenericLattice, "Pd", 3),
                (:fcc111, TriangularLattice, "Pd", 3),
                (:fcc211, GenericLattice, "Pd", 6),
                (:bcc100, SquareLattice, "Fe", 3),
                (:bcc110, GenericLattice, "Fe", 3),
                (:bcc111, TriangularLattice, "Fe", 3),
                (:hcp0001, TriangularLattice, "Ti", 3),
                (:hcp10m10, GenericLattice, "Ti", 3),
                (:diamond100, SquareLattice, "C", 3),
                (:diamond111, TriangularLattice, "C", 3),
            ]
            for (surface, geometry, atom, nx) in top_cases, layers in 1:6
                site = surface == :fcc211 ? "step_edge_ontop" : "ontop"
                lattice = AtomicLattice{1,geometry}(
                    lattice_atom=atom, surface=surface,
                    supercell_dimensions=(nx, 4, layers), lattice_constant=4.0,
                    periodicity=(true, true, false), adsorbate_atoms=["H"],
                    coverage=1.0, num_nearest_neighbors=0,
                    type_of_sites=[site], adsorbate_height=1.25)
                positions = FreeBird.AbstractWalkers.pyconvert(
                    Matrix{Float64}, lattice.ase_lattice.get_positions())
                tags = FreeBird.AbstractWalkers.pyconvert(
                    Vector{Int}, lattice.ase_lattice.get_tags())
                substrate = positions[tags .> 0, :]
                adsorbates = positions[tags .== 0, :]
                z_top = maximum(substrate[:, 3])
                top = substrate[isapprox.(substrate[:, 3], z_top; atol=1e-8), :]
                @test num_sites(lattice) == size(top, 1)
                @test size(adsorbates, 1) == size(top, 1)
                @test all(isapprox.(adsorbates[:, 3], z_top + 1.25; atol=1e-8))
                cell = FreeBird.AbstractWalkers.pyconvert(
                    Matrix{Float64}, lattice.ase_lattice.get_cell())
                inplane = [cell[1, 1] cell[2, 1]; cell[1, 2] cell[2, 2]]
                # Each adsorbate must sit above exactly one top-layer atom after periodic wrapping.
                for adsorbate in eachrow(adsorbates)
                    matches = count(eachrow(top)) do substrate_atom
                        delta = inplane \ (adsorbate[1:2] - substrate_atom[1:2])
                        maximum(abs.(delta - round.(delta))) < 1e-8
                    end
                    @test matches == 1
                end
            end
            for c in (2.0, 6.4)
                lattice = AtomicLattice{1,GenericLattice}(
                    lattice_atom="Ti", surface=:hcp10m10,
                    supercell_dimensions=(3, 4, 3), lattice_constant=4.0,
                    lattice_constant_c=c, periodicity=(true, true, false),
                    adsorbate_atoms=["H"], coverage=0.0,
                    num_nearest_neighbors=1, type_of_sites=["ontop"])
                @test num_sites(lattice) == 6
                @test nn_distance(lattice) ≈ min(4.0, c)
                @test all(!isempty(shells[1]) for shells in lattice.neighbors)
            end
        end

        hcp = AtomicLattice{1,TriangularLattice}(
            lattice_atom="Ti", surface=:hcp0001,
            supercell_dimensions=(2, 2, 2), lattice_constant=2.95,
            lattice_constant_c=4.8, periodicity=(true, true, false),
            adsorbate_atoms=["H"], coverage=0.0,
            num_nearest_neighbors=0, type_of_sites=["hcp"])
        hcp_positions = FreeBird.AbstractWalkers.pyconvert(
            Matrix{Float64}, hcp.ase_lattice.get_positions())
        @test hcp.lattice_constant_c == 4.8
        @test maximum(hcp_positions[:, 3]) - minimum(hcp_positions[:, 3]) ≈ 2.4
        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            lattice_constant_c=5.0, periodicity=(true, true, false),
            adsorbate_atoms=["H"], coverage=0.0,
            num_nearest_neighbors=0, type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{1,TriangularLattice}(
            lattice_atom="Ti", surface=:hcp0001,
            supercell_dimensions=(2, 2, 2), lattice_constant=2.95,
            lattice_constant_c=0.0, periodicity=(true, true, false),
            adsorbate_atoms=["H"], coverage=0.0,
            num_nearest_neighbors=0, type_of_sites=["hcp"])

        triangular = AtomicLattice{1,TriangularLattice}(
            lattice_atom="Pd", surface="FCC(111)",
            supercell_dimensions=(4, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=1,
            type_of_sites=["bridge", "fcc", "hcp"])
        @test triangular.surface == :fcc111
        @test num_sites(triangular) == 5 * 4 * 4

        triangular_multi = AtomicLattice{2,TriangularLattice}(
            lattice_atom="Pd", surface=:fcc111,
            supercell_dimensions=(4, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O", "H"],
            components=[3, 5], num_nearest_neighbors=1,
            type_of_sites=["fcc"])
        multi_counts = occupied_site_count(triangular_multi)
        for _ in 1:20
            lattice_random_walk!(triangular_multi)
        end
        geometric_cluster_swap!(triangular_multi, 0.35)
        @test occupied_site_count(triangular_multi) == multi_counts
        @test all(sum(component[i] for component in triangular_multi.components) <= 1
                  for i in 1:num_sites(triangular_multi))

        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc111,
            supercell_dimensions=(4, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["fcc"])
        @test_throws ArgumentError AtomicLattice{1,TriangularLattice}(
            lattice_atom="Pd", surface=:fcc111,
            supercell_dimensions=(4, 4, 2), lattice_constant=3.947,
            periodicity=(false, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["fcc"])
        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:not_a_surface,
            supercell_dimensions=(4, 4, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false),
            adsorbate_atoms=["NotAnElement"], components=[0],
            num_nearest_neighbors=0, type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{2,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O", "O"],
            components=[0, 0], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{:one,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            components=[0], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{1,:SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            components=[0], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["X"],
            components=[1], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="X", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            components=[0], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        mutable_symbols = AtomicLattice{2,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O", "H"],
            components=[0, 0], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        mutable_symbols.adsorbate_atoms[2] = "O"
        @test_throws ArgumentError sync_ase_lattice!(mutable_symbols)
        mutable_symbols.adsorbate_atoms[2] = "NotAnElement"
        @test_throws ArgumentError sync_ase_lattice!(mutable_symbols)
        @test_throws ArgumentError AtomicLattice{1,GenericLattice}(
            lattice_atom="Pd", surface=:fcc211,
            supercell_dimensions=(4, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["step_edge_ontop"])
        @test_throws ArgumentError AtomicLattice{1,GenericLattice}(
            lattice_atom="Pd", surface=:fcc211,
            supercell_dimensions=(6, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["ontop"])
        @test_throws ArgumentError AtomicLattice{1,GenericLattice}(
            lattice_atom="Ti", surface=:hcp10m10,
            supercell_dimensions=(4, 3, 2), lattice_constant=2.95,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["ontop"])
        normalized_hcp = AtomicLattice{1,GenericLattice}(
            lattice_atom="Ti", surface="hcp(10-10)",
            supercell_dimensions=(2, 4, 2), lattice_constant=2.95,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=0,
            type_of_sites=["ontop"])
        @test normalized_hcp.surface == :hcp10m10
    end

    @testset "fcc100 site families and boundaries" begin
        for dims in ((1, 1, 1), (2, 2, 1), (3, 4, 1)),
            pbc in ((true, true, false), (false, false, false),
                    (true, false, false), (false, true, false))
            nx, ny, _ = dims
            slab = AbstractWalkers._build_atomic_surface(:fcc100, "Pd", dims, 3.947)
            slab.set_pbc(pbc)
            expected = Dict(
                "ontop" => nx * ny,
                "bridge" => (pbc[1] ? nx : nx - 1) * ny +
                            nx * (pbc[2] ? ny : ny - 1),
                "hollow" => (pbc[1] ? nx : nx - 1) *
                            (pbc[2] ? ny : ny - 1),
            )
            for site in ("ontop", "bridge", "hollow")
                sites = AbstractWalkers._ase_surface_sites(
                    slab, :fcc100, dims, pbc, [site])
                @test length(sites) == expected[site]
                @test length(unique(sites)) == length(sites)
            end
        end

        periodic_bridge = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(4, 4, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=1,
            type_of_sites=["bridge"])
        finite_bridge = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(4, 4, 1), lattice_constant=3.947,
            periodicity=(false, false, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=1,
            type_of_sites=["bridge"])
        mixed_bridge = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(3, 4, 1), lattice_constant=3.947,
            periodicity=(true, false, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=0,
            type_of_sites=["bridge"])
        @test num_sites(periodic_bridge) == 32
        @test num_sites(finite_bridge) == 24
        @test num_sites(mixed_bridge) == 21

        @test_throws ArgumentError AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, true), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=1,
            type_of_sites=["hollow"])

        one_site_mlip = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(1, 1, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        @test num_sites(one_site_mlip) == 1
        @test isempty(only(one_site_mlip.neighbors))
        @test_nowarn geometric_cluster_swap!(one_site_mlip, 0.5)
        @test_throws ArgumentError geometric_cluster_swap!(one_site_mlip, NaN)

        # Retry an invalid pivot. Fail only if no site is an inversion center.
        mixed_centers = AtomicLattice{1,TriangularLattice}(
            lattice_atom="Pd", surface=:fcc111,
            supercell_dimensions=(3, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["bridge", "fcc", "hcp", "ontop"])
        count_before = n_occupied(mixed_centers)
        Random.seed!(11)
        first_pivot = rand(1:num_sites(mixed_centers))
        @test isempty(
            FreeBird.AbstractWalkers._ensure_atomic_reflection_row!(
                mixed_centers, first_pivot))
        Random.seed!(11)
        @test_nowarn geometric_cluster_swap!(mixed_centers, 0.35)
        @test n_occupied(mixed_centers) == count_before
        @test !isempty(mixed_centers.reflection_row)

        no_center = AtomicLattice{1,TriangularLattice}(
            lattice_atom="Fe", surface=:bcc111,
            supercell_dimensions=(3, 4, 3), lattice_constant=2.87,
            periodicity=(true, true, false), adsorbate_atoms=["H"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["hollow", "ontop"])
        @test_throws ArgumentError geometric_cluster_swap!(no_center, 0.35)

        finite_cluster = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(3, 4, 2), lattice_constant=3.947,
            periodicity=(false, false, false), adsorbate_atoms=["H"],
            coverage=0.25, num_nearest_neighbors=1,
            type_of_sites=["hollow"])
        @test_throws ArgumentError geometric_cluster_swap!(finite_cluster, 0.35)

        one_site_bulk = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(1, 1, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=1.0, num_nearest_neighbors=1,
            image_multiplicity=true, type_of_sites=["hollow"])
        @test one_site_bulk.image_multiplicity
        @test only(only(one_site_bulk.neighbors)) == fill(1, 4)

        rng = AbstractWalkers.Random
        rng.seed!(0x5eed)
        expected_next = rand()
        rng.seed!(0x5eed)
        AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=1,
            type_of_sites=["hollow"])
        @test rand() == expected_next
    end

    @testset "skew-cell minimum images" begin
        triangular = AtomicLattice{1,TriangularLattice}(
            lattice_atom="Pd", surface=:fcc111,
            supercell_dimensions=(4, 4, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=2,
            type_of_sites=["fcc"])
        @test all(length(shells[1]) == 6 for shells in triangular.neighbors)
        @test all(length(shells[2]) == 6 for shells in triangular.neighbors)

        cell = [1.0 0.5 0.0; 0.0 sqrt(3) / 2 0.0; 0.0 0.0 0.0]
        reciprocal = zeros(3, 3)
        reciprocal[1:2, 1:2] = inv(cell[1:2, 1:2])
        displacement = cell * [0.49, 0.49, 0.0]
        distance = AbstractWalkers._atomic_minimum_image_distance(
            cell, reciprocal, (true, true, false), zeros(3), displacement)
        expected_displacement = cell * [-0.51, 0.49, 0.0]
        @test distance ≈ sqrt(sum(abs2, expected_displacement)) atol=1e-12

        pathological_cell = [
            1.6791675721341695 1.0904770604851692 0.0
            0.0                0.021782811450899876 0.0
            0.0                0.0                  0.0
        ]
        fractional = [-0.20256242401168, 0.46079445241201067, 0.0]
        cartesian = pathological_cell * fractional
        positions = [0.0 0.0 0.0;
                     cartesian[1] cartesian[2] cartesian[3]]
        cutoff = 0.29710382748644854
        image_neighbors = AbstractWalkers._atomic_neighbors(
            pathological_cell, positions, (true, true, false), [cutoff];
            image_multiplicity=true)
        brute_count = 0
        for n1 in -40:40, n2 in -40:40
            image = cartesian + pathological_cell * [n1, n2, 0]
            sqrt(sum(abs2, image)) <= cutoff && (brute_count += 1)
        end
        @test count(==(2), image_neighbors[1][1]) == brute_count
    end

    @testset "Nearly equal periods and partial periodicity" begin
        b = 1.0 + 1e-9
        cell = [1.0 0 0; 0 b 0; 0 0 0]
        for (pbc, expected) in (((true, true, false), [1.0, hypot(1.0, b), 2.0]),
                                ((false, true, false), [b, 2b, 3b]))
            cutoffs = AbstractWalkers._site_shell_cutoffs(
                zeros(1, 3), cell, pbc, 3; image_multiplicity=true)
            @test cutoffs ≈ expected .* (1 + 1e-8) rtol=1e-13
        end
    end
end
