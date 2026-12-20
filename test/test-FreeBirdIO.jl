@testset "FreeBirdIO Tests" begin
    
    @testset "set_pbc" begin
        box = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]u"Å"
        boundary_conditions = (true, true, true)
        sys = FlexibleSystem([Atom(:H, [0, 0, 1.]u"Å")], box, boundary_conditions)
        at = Atoms(sys)
        pbc = [true, false, true]
        flex_sys = FreeBirdIO.set_pbc(at, pbc)
        @test periodicity(flex_sys) == Tuple(pbc)
    end

    @testset "convert_system_to_walker" begin
        at = FlexibleSystem(FreeBirdIO.generate_random_starting_config(100.0, 1))
        walker = convert_system_to_walker(at, false)
        @test walker.energy == 0.0u"eV"
        @test walker.iter == 0
        @test walker.list_num_par == [1]
        @test walker.frozen == [false]
        @test walker.energy_frozen_part == 0.0u"eV"
    end

    @testset "convert_walker_to_system" begin
        walker = AtomWalker(FreeBirdIO.generate_random_starting_config(100.0, 1))
        sys = convert_walker_to_system(walker)
        @test sys isa AbstractSystem
    end

    @testset "append_system" begin
        box = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]u"Å"
        boundary_conditions = (true, true, true)
        at1 = FlexibleSystem([Atom(:H, [0, 0, 1.]u"Å")], box, boundary_conditions)
        at2 = FlexibleSystem([Atom(:H, [0, 0, 3.]u"Å")], box, boundary_conditions)
        new_sys = append_system(at1, at2)
        @test new_sys isa FastSystem
        @test length(new_sys.position) == 2
    end

    @testset "generate_random_starting_config" begin
        volume_per_particle = 10.0
        num_particle = 5
        sys = FreeBirdIO.generate_random_starting_config(volume_per_particle, num_particle)
        @test sys isa FastSystem
        @test length(sys.position) == num_particle
    end

    @testset "generate_multi_type_random_starting_config" begin
        volume_per_particle = 10.0
        num_particle = [3, 2]
        particle_types = [:H, :O]
        sys = FreeBirdIO.generate_multi_type_random_starting_config(volume_per_particle, num_particle; particle_types=particle_types)
        @test sys isa FastSystem
        @test length(sys.position) == sum(num_particle)
    end

    @testset "generate_initial_configs" begin
        num_walkers = 3
        volume_per_particle = 10.0
        num_particle = 5
        configs = generate_initial_configs(num_walkers, volume_per_particle, num_particle)
        @test length(configs) == num_walkers
        @test all(config -> config isa FastSystem, configs)
    end

    @testset "DataSavingStrategy structs" begin
        save_every_n = SaveEveryN()
        @test save_every_n.df_filename == "output_df.csv"
        @test save_every_n.wk_filename == "output.traj.extxyz"
        @test save_every_n.ls_filename == "output.ls.extxyz"
        @test save_every_n.n_traj == 100
        @test save_every_n.n_snap == 1000

        save_every_n_custom = SaveEveryN("custom_df.csv", "custom.traj.extxyz", "custom.ls.extxyz", 200, 2000, 200)

        @test save_every_n_custom.df_filename == "custom_df.csv"
        @test save_every_n_custom.wk_filename == "custom.traj.extxyz"
        @test save_every_n_custom.ls_filename == "custom.ls.extxyz"
        @test save_every_n_custom.n_traj == 200
        @test save_every_n_custom.n_snap == 2000
        @test save_every_n_custom.n_info == 200

        save_free_part_every_n = SaveFreePartEveryN()
        @test save_every_n.df_filename == "output_df.csv"
        @test save_every_n.wk_filename == "output.traj.extxyz"
        @test save_every_n.ls_filename == "output.ls.extxyz"
        @test save_every_n.n_traj == 100
        @test save_every_n.n_snap == 1000
        @test save_every_n.n_info == 1

        save_free_part_every_n_custom = SaveFreePartEveryN("custom_df.csv", "custom.traj.extxyz", "custom.ls.extxyz", 200, 2000, 200)
        @test save_every_n_custom.df_filename == "custom_df.csv"
        @test save_every_n_custom.wk_filename == "custom.traj.extxyz"
        @test save_every_n_custom.ls_filename == "custom.ls.extxyz"
        @test save_every_n_custom.n_traj == 200
        @test save_every_n_custom.n_snap == 2000
    end

    @testset "extract free part" begin
        sys = FreeBirdIO.generate_multi_type_random_starting_config(10.0, [1, 2, 3], particle_types=[:H, :O, :H])
        walker = AtomWalker(sys; freeze_species=[:H])
        free = FreeBirdIO.extract_free_par(walker)
        @test length(free.configuration) == 2
        @test all([!frozen for frozen in free.frozen])
        @test all(ChemicalSpecies(:O) in free.configuration.species)
    end

    @testset "save and read configurations" begin
        volume_per_particle = 10.0
        num_particle = [3, 2]
        particle_types = [:H, :O]
        sys = FreeBirdIO.generate_multi_type_random_starting_config(volume_per_particle, num_particle; particle_types=particle_types)
        walker = AtomWalker(sys)
        FreeBirdIO.write_single_walker("test.traj.extxyz", walker)
        @test isfile("test.traj.extxyz")
        readin_config = FreeBirdIO.read_single_config("test.traj.extxyz")
        @test readin_config isa FlexibleSystem
        @test length(readin_config) == sum(num_particle)
        @test periodicity(readin_config) == (true, true, true) # which is wrong
        readin_config = FreeBirdIO.read_single_config("test.traj.extxyz", pbc="FFF")
        @test periodicity(readin_config) == (false, false, false) # which is correct
        rm("test.traj.extxyz", force=true)

        walkers  = [AtomWalker(FreeBirdIO.generate_multi_type_random_starting_config(volume_per_particle, num_particle; particle_types=particle_types)) for _ in 1:3]
        write_walkers("walkers.traj.extxyz", walkers)
        @test isfile("walkers.traj.extxyz")
        readin_walkers = read_walkers("walkers.traj.extxyz"; resume=false)
        @test length(readin_walkers) == 3
        @test all(walker -> walker isa AtomWalker, readin_walkers)

        readin_single = read_single_walker("walkers.traj.extxyz"; resume=false)
        @test readin_single isa AtomWalker
        @test periodicity(readin_single.configuration) == (true, true, true) # which is wrong
        readin_single = read_single_walker("walkers.traj.extxyz", pbc="FFF"; resume=false)
        @test periodicity(readin_single.configuration) == (false, false, false) # which is correct

        rm("walkers.traj.extxyz", force=true)
        
    end
        


end
@testset "Overlap-aware periodic starting configurations" begin
    # Minimum-image pairwise distance under the generated system's own metric
    function _test_min_dist(sys)
        L = ustrip(u"Å", cell_vectors(sys)[1][1])
        pbc = periodicity(sys)
        n = length(sys)
        dmin = Inf
        for i in 1:(n - 1), j in (i + 1):n
            d2 = 0.0
            for k in 1:3
                δ = ustrip(u"Å", position(sys, i)[k] - position(sys, j)[k])
                if pbc[k]
                    δ -= L * round(δ / L)
                end
                d2 += δ^2
            end
            dmin = min(dmin, sqrt(d2))
        end
        return dmin
    end

    @testset "Default path is stream-neutral" begin
        Random.seed!(31415)
        sys_new = FreeBirdIO.generate_random_starting_config(100.0, 5)
        Random.seed!(31415)
        box_length = (100.0 * 5)^(1 / 3)
        legacy_positions = [[rand(), rand(), rand()] .* box_length * u"Å" for _ in 1:5]
        @test all(position(sys_new, i) == SVector{3}(legacy_positions[i]) for i in 1:5)
        @test periodicity(sys_new) == (false, false, false)
    end

    @testset "Periodicity propagation" begin
        sys = FreeBirdIO.generate_random_starting_config(100.0, 3; periodicity=(true, true, false))
        @test periodicity(sys) == (true, true, false)
        sys_p = FreeBirdIO.generate_random_starting_config(100.0, 3; periodicity=(true, true, true))
        @test periodicity(sys_p) == (true, true, true)
    end

    @testset "Separation invariant at a dense point" begin
        # 24 particles at 15.625 A^3 each (box 7.211 A): packing fraction 0.257
        # at the 2.125 A separation, safely under the sequential-insertion regime
        Random.seed!(2718)
        sys = FreeBirdIO.generate_random_starting_config(15.625, 24;
            periodicity=(true, true, true), min_separation=2.125, max_attempts=5000)
        @test length(sys) == 24
        @test _test_min_dist(sys) >= 2.125
        Random.seed!(2718)
        sys_m = FreeBirdIO.generate_random_starting_config(15.625, 24;
            periodicity=(true, true, false), min_separation=2.125, max_attempts=5000)
        @test _test_min_dist(sys_m) >= 2.125
    end

    @testset "Infeasible packing throws" begin
        Random.seed!(1618)
        @test_throws ArgumentError FreeBirdIO.generate_random_starting_config(15.625, 24;
            periodicity=(true, true, true), min_separation=4.0, max_attempts=200)
    end

    @testset "Lattice starting configuration" begin
        sys1 = FreeBirdIO.generate_lattice_starting_config(12.5, 100)
        sys2 = FreeBirdIO.generate_lattice_starting_config(12.5, 100)
        @test length(sys1) == 100
        @test periodicity(sys1) == (true, true, true)
        # deterministic at jitter = 0
        @test all(position(sys1, i) == position(sys2, i) for i in 1:100)
        # separation bound: at least the grid spacing (100 sites on a 5^3 grid)
        @test _test_min_dist(sys1) >= 12.5 / 5 - 1e-9
        # partial fill keeps the bound
        sys3 = FreeBirdIO.generate_lattice_starting_config(12.5, 30)
        @test length(sys3) == 30
        @test _test_min_dist(sys3) >= 12.5 / ceil(Int, cbrt(30)) - 1e-9
        # jitter: seeded reproducibility and the documented separation bound
        Random.seed!(999)
        sysj1 = FreeBirdIO.generate_lattice_starting_config(12.5, 100; jitter=0.2)
        Random.seed!(999)
        sysj2 = FreeBirdIO.generate_lattice_starting_config(12.5, 100; jitter=0.2)
        @test all(position(sysj1, i) == position(sysj2, i) for i in 1:100)
        @test _test_min_dist(sysj1) >= 12.5 / 5 - 2 * sqrt(3) * 0.2 - 1e-9
        @test_throws ArgumentError FreeBirdIO.generate_lattice_starting_config(12.5, 0)
    end
end

@testset "AtomicLattice checkpoints" begin
    @testset "Long occupation masks and finite energies" begin
        mktempdir() do directory
            path = joinpath(directory, "large.extxyz")
            for (n, species) in ((100, ["O"]), (72, ["O", "H"]))
                lattice = AtomicLattice{length(species),SquareLattice}(
                    lattice_atom="Pd", supercell_dimensions=(n, n, 1),
                    lattice_constant=3.947, periodicity=(true, true, false),
                    adsorbate_atoms=species, components=ones(Int, length(species)),
                    num_nearest_neighbors=0, type_of_sites=["hollow"])
                walker = LatticeWalker(lattice; energy=floatmax(Float64) * u"eV")
                write_single_walker(path, walker, false)
                write_single_walker(path, walker, true)
                restored = read_walkers(path)
                @test length(restored) == 2
                @test all(w -> w.energy == walker.energy, restored)
                @test all(w -> w.configuration.components == lattice.components, restored)
            end
        end
    end

    @testset "AtomicLattice resume preserves energy ordering" begin
        lattice = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", supercell_dimensions=(2, 2, 1),
            lattice_constant=3.947, periodicity=(true, true, false),
            adsorbate_atoms=["O"], components=[[true, false, false, false]],
            num_nearest_neighbors=0, type_of_sites=["hollow"])
        low = LatticeWalker(lattice; energy=(-0.125 - 1e-12) * u"eV")
        high = LatticeWalker(deepcopy(lattice); energy=(-0.125 + 1e-12) * u"eV")
        swap_sites!(high.configuration, 1, 2)
        mktempdir() do directory
            path = joinpath(directory, "rank.extxyz")
            write_walkers(path, [low])
            write_single_walker(path, high, true)
            restored = read_walkers(path)
            @test getfield.(restored, :energy) == [low.energy, high.energy]
            @test restored[1].energy < restored[2].energy
            h = GenericLatticeHamiltonian(-0.125, Float64[], u"eV")
            liveset = LatticeGasWalkers(restored, h; assign_energy=false)
            sort_by_energy!(liveset)
            @test is_occupied(first(liveset.walkers).configuration, 2)

            raw = read(path, String)
            for damaged in (replace(raw, "atomic_lattice_schema=2" => "atomic_lattice_schema=1"),
                            replace(raw, "energy_f64=" => "energy_f64=\"f64=-0.125\" energy_f64="))
                write(path, damaged)
                @test_throws ArgumentError read_walkers(path)
                @test_throws ArgumentError write_single_walker(path, low, true)
                @test read(path, String) == damaged
            end
            write(path, raw)
            frame = read_single_config(path)
            @test frame.data[:energy] isa Real
            for (key, value) in ((:energy, NaN), (:energy, 1.0),
                                 (:energy_f64, "f64=Inf"), (:energy_f64, "invalid"))
                damaged = deepcopy(frame)
                damaged.data[key] = value
                @test_throws ArgumentError convert_system_to_walker(damaged, true)
            end
            delete!(frame.data, :energy_f64)
            @test_throws ArgumentError convert_system_to_walker(frame, true)
            frame.data[:atomic_lattice_schema] = 1
            @test convert_system_to_walker(frame, true).energy == frame.data[:energy] * u"eV"
        end
    end

    @testset "Ordinary extXYZ with a third-party schema key" begin
        mktempdir() do directory
            path = joinpath(directory, "ordinary.extxyz")
            write(path, "1\nLattice=\"4 0 0 0 4 0 0 0 4\" Properties=species:S:1:pos:R:3 " *
                        "pbc=\"F F F\" atomic_lattice_schema=42\nPd 0 0 0\n")
            @test periodicity(read_single_config(path; pbc="TTT")) == (true, true, true)
            @test periodicity(only(read_configs(path; pbc="TTT"))) == (true, true, true)
            @test read_single_walker(path) isa AtomWalker
            atom = AtomWalker(FreeBirdIO.generate_random_starting_config(10.0, 1))
            write_single_walker(path, atom, true)
            @test length(read_walkers(path)) == 2

            for marker in ("", "freebird_walker=AtomWalker",
                           "freebird_walker=AtomWalker site_geometry_fingerprint=xyz")
                write(path, "1\natomic_lattice_schema=42 component_occupations=2 $marker\nPd 0 0 0\n")
                @test read_single_walker(path) isa AtomWalker
                write_single_walker(path, atom, true)
                @test length(read_walkers(path)) == 2
            end
            missing_marker = FlexibleSystem(atom.configuration; freebird_walker=missing)
            @test convert_system_to_walker(missing_marker, true) isa AtomWalker
        end
    end

    @testset "AtomicLattice extXYZ round trip" begin
        lattice = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd",
            supercell_dimensions=(4, 4, 1),
            lattice_constant=3.947,
            periodicity=(true, true, false),
            adsorbate_atoms=["O"],
            coverage=0.25,
            num_nearest_neighbors=2,
            type_of_sites=["hollow"])
        lattice.components[1] .= false
        lattice.components[1][[1, 6, 11]] .= true
        walker = LatticeWalker(lattice; energy=-1.25u"eV", iter=7)

        filename = "atomic_lattice.traj.extxyz"
        write_walkers(filename, [walker])
        @test isfile(filename)
        @test length(lattice.ase_lattice) == 19

        frames = read_configs(filename)
        @test length(frames) == 1
        @test frames[1].data[:freebird_walker] == "AtomicLattice"
        @test frames[1].data[:energy_convention] == "bare_E_v1"
        @test frames[1].data[:atomic_lattice_schema] == 2
        @test frames[1].data[:ase_surface] == "fcc100"
        @test startswith(frames[1].data[:site_geometry_fingerprint], "fnv64=")
        @test frames[1].data[:component_occupations] == "bits=1000010000100000"

        restored = read_single_walker(filename)
        @test restored isa LatticeWalker{1}
        @test restored.energy == walker.energy
        @test restored.iter == walker.iter
        @test restored.configuration isa AtomicLattice{1,SquareLattice}
        @test restored.configuration.components == lattice.components
        @test restored.configuration.periodicity == lattice.periodicity
        @test length(restored.configuration.ase_lattice) == 19
        fresh = read_single_walker(filename; resume=false)
        @test fresh.energy == 0.0u"eV"
        @test fresh.iter == 0
        @test fresh.configuration.components == lattice.components

        numeric_metadata = deepcopy(frames[1])
        numeric_metadata.data[:lattice_constant] = lattice.lattice_constant
        numeric_metadata.data[:adsorbate_height] = lattice.adsorbate_height
        numeric_restored = convert_system_to_walker(numeric_metadata, true)
        @test numeric_restored.configuration.all_sites == lattice.all_sites
        @test numeric_restored.configuration.components == lattice.components

        @testset "impossible frame dimensions fail before slab allocation" begin
            namespace = FreeBird.EnergyEval.pydict()
            namespace["build"] = FreeBird.AbstractWalkers.ase.build
            FreeBird.EnergyEval.pyimport("builtins").exec("""
original_builder = build.fcc100
builder_called = False
def guarded_builder(*args, **kwargs):
    global builder_called
    builder_called = True
    raise RuntimeError('invalid frame reached slab allocation')
build.fcc100 = guarded_builder
""", namespace)
            try
                for dimensions in ("1000000,1000000,1000000",
                                   "$(typemax(Int)),2,1", "0,2,1", "-1,2,1")
                    corrupted = deepcopy(frames[1])
                    corrupted.data[:supercell_dimensions] = dimensions
                    @test_throws ArgumentError convert_system_to_walker(corrupted, true)
                    @test_throws ArgumentError convert_system_to_walker(corrupted, false)
                end
                @test !FreeBird.EnergyEval.pyconvert(Bool, namespace["builder_called"])
            finally
                FreeBird.AbstractWalkers.ase.build.fcc100 = namespace["original_builder"]
            end
        end

        @testset "chemical symbols retain their text identity" begin
            for (substrate, species) in (("Pd", ["F"]), ("F", ["H"]),
                                         ("Pd", ["F", "H"]), ("Pd", ["H", "F"]))
                configuration = AtomicLattice{length(species),SquareLattice}(
                    lattice_atom=substrate, supercell_dimensions=(2, 2, 1),
                    lattice_constant=3.947, periodicity=(true, true, false),
                    adsorbate_atoms=species, components=fill(1, length(species)),
                    num_nearest_neighbors=0, type_of_sites=["hollow"])
                mktempdir() do directory
                    path = joinpath(directory, "symbols.extxyz")
                    original = LatticeWalker(configuration)
                    write_single_walker(path, original, false)
                    write_single_walker(path, original, true)
                    for restored in read_walkers(path)
                        @test restored.configuration.lattice_atom == substrate
                        @test restored.configuration.adsorbate_atoms == species
                        @test restored.configuration.components == configuration.components
                    end
                    frame = first(read_configs(path))
                    @test startswith(frame.data[:lattice_atom], "symbols=")
                    @test startswith(frame.data[:adsorbate_atoms], "symbols=")
                    # ExtXYZ can read an unprefixed fluorine symbol (F) as false.
                    frame.data[:lattice_atom] = substrate == "F" ? false : substrate
                    frame.data[:adsorbate_atoms] = species == ["F"] ?
                        false : join(species, ',')
                    decoded = convert_system_to_walker(frame, true).configuration
                    @test decoded.lattice_atom == substrate
                    @test decoded.adsorbate_atoms == species
                    @test decoded.components == configuration.components
                end
            end
        end

        raw_frame = read(filename, String)
        @testset "AtomicLattice checkpoint integrity" begin
            mktempdir() do dir
                path = joinpath(dir, "checkpoint.extxyz")
                batch = [LatticeWalker(lattice; iter=i) for i in (8, 9)]
                invalid = LatticeWalker(lattice; energy=Inf * u"eV")
                for extension in ("XYZ", "EXTXYZ")
                    output = joinpath(dir, "checkpoint.$extension")
                    write_walkers(output, batch)
                    @test getfield.(read_walkers(output), :iter) == [8, 9]
                    original = read(output)
                    for append in (true, false)
                        @test_throws ArgumentError write_walkers(
                            output, [walker, invalid]; append=append)
                        @test read(output) == original
                    end
                end

                if Sys.isunix()
                    @testset "Checkpoint permissions and symbolic links" begin
                        write_walkers(path, [walker])
                        chmod(path, 0o600)
                        write_walkers(path, batch)
                        @test filemode(path) & 0o777 == 0o600

                        link = joinpath(dir, "latest.extxyz")
                        symlink(basename(path), link)
                        original = read(path)
                        @test_throws ArgumentError write_walkers(link, [walker, invalid])
                        @test read(path) == original
                        write_walkers(link, [walker])
                        @test islink(link)
                        @test read(path, String) == raw_frame
                        @test filemode(path) & 0o777 == 0o600

                        dangling = joinpath(dir, "missing.extxyz")
                        symlink("absent.extxyz", dangling)
                        @test_throws ArgumentError write_walkers(dangling, batch)
                        @test islink(dangling)

                        chmod(path, 0o400)
                        try
                            if applicable(iswritable, path) && !iswritable(path)
                                @test_throws SystemError write_walkers(path, batch)
                                @test read(path, String) == raw_frame
                            end
                        finally
                            chmod(path, 0o600)
                        end
                    end
                end

                @testset "Incomplete checkpoint append" begin
                    write(path, raw_frame)
                    io = IOBuffer(maxsize=sizeof(raw_frame) + 1)
                    write(io, raw_frame)
                    @test_throws ErrorException FreeBirdIO._append_atomic_frames(io, path, "")
                    write(path, take!(io))
                    @test read(path, String) == raw_frame
                    @test read_single_walker(path).iter == walker.iter
                end

                for ending in ("", "\n")
                    write(path, rstrip(raw_frame) * ending)
                    write_walkers(path, batch; append=true)
                    @test getfield.(read_walkers(path), :iter) == [7, 8, 9]
                end

                partial = join(split(raw_frame, '\n')[1:4], '\n') * "\n"
                no_count = split(raw_frame, '\n'; limit=2)[2]
                for broken in (partial, raw_frame * "\n", raw_frame * partial,
                               no_count, "?\n" * no_count, "\n" * raw_frame)
                    write(path, broken)
                    @test_throws ArgumentError write_walkers(path, batch; append=true)
                    @test read(path, String) == broken
                    @test_throws ArgumentError read_walkers(path)
                    write_walkers(path, LatticeWalker{1}[])
                    @test read(path, String) == broken
                end

                legacy = replace(raw_frame, "atomic_lattice_schema=2" => "atomic_lattice_schema=1",
                                 " energy_f64=\"f64=-1.25\"" => "")
                write(path, legacy)
                @test read_single_walker(path).energy == walker.energy

                with_z = replace(raw_frame, "species:S:1" => "species:S:1:Z:I:1",
                                 "\nPd " => "\nPd 46 ", "\nO " => "\nO 8 ")
                write(path, with_z)
                @test read_single_walker(path).configuration.components == lattice.components

                for damaged in (replace(raw_frame, r"^19" => "19x"),
                                replace(raw_frame, r"^19" => "19.1"),
                                replace(raw_frame, r"^19" => string(2^32 + 19)),
                                replace(with_z, "Pd 46 " => "Pd $(2^32 + 46) "; count=1),
                                replace(legacy, "energy=-1.25" => "energy=3000000000"),
                                replace(raw_frame, "energy=-1.25" => "energy=4294967296",
                                        "f64=-1.25" => "f64=0.0"),
                                replace(raw_frame, "4,4,1" => "4294967300 4 1"),
                                replace(raw_frame, "num_nearest_neighbors=2" => "num_nearest_neighbors=99"),
                                replace(raw_frame, "iter=7" => ""),
                                replace(raw_frame, "energy_f64=" => "other="),
                                replace(raw_frame, "pbc=\"T T F\"" =>
                                    "pbc=\"F F F\" periodicity=[T, T, F]"),
                                replace(raw_frame, "image_multiplicity=0" => "image_multiplicity=$(2^32 + 1)"),
                                replace(raw_frame, "num_nearest_neighbors=2" => "num_nearest_neighbors=$(2^32 + 1)"),
                                replace(raw_frame, "atomic_lattice_schema=2" => "atomic_lattice_schema=$(2^32 + 2)"),
                                replace(raw_frame, "num_nearest_neighbors=2" =>
                                        "num_nearest_neighbors=2 num_nearest_neighbors=1"),
                                replace(raw_frame, "iter=7" => "year='24 iter=7 author=O'Connor iter=8"),
                                replace(raw_frame, "\nPd " => "\nPt "; count=1))
                    write(path, raw_frame * damaged)
                    @test_throws ArgumentError read_walkers(path)
                    @test_throws ArgumentError write_walkers(path, batch; append=true)
                    @test read(path, String) == raw_frame * damaged
                end

                # Only checkpoint fields must be unique and fit ExtXYZ's integer range.
                changed = deepcopy(walker)
                set_occupied!(changed.configuration, 2, true)
                for extra in ("note=first note=second", "run_id=4294967303")
                    write(path, replace(raw_frame, "iter=7" => "iter=7 $extra"))
                    write_single_walker(path, changed, true)
                    original, appended = read_walkers(path)
                    @test original.configuration.components == lattice.components
                    @test appended.configuration.components == changed.configuration.components
                    @test changed.configuration.components[1][2]
                end

                @testset "Checkpoint header with $header" for header in (
                    "note=\"trial iter=3 failed\" iter=7", "iter=7 note={trial iter=3 failed}",
                    "iter=7 note=[\"trial [2] energy=3 failed\"]", "year='24 iter=7 author=O'Connor")
                    write(path, replace(raw_frame, "iter=7" => header))
                    @test read_single_walker(path).iter == 7
                    write_walkers(path, batch; append=true)
                    @test getfield.(read_walkers(path), :iter) == [7, 8, 9]
                end

                for extension in (".pdb", ".gro")
                    @test_throws ArgumentError write_walkers(path * extension, batch)
                    @test !isfile(path * extension)
                end

                write_walkers(path, batch)
                original = read(path)
                too_large = LatticeWalker(lattice; iter=2^31)
                for append in (false, true)
                    @test_throws ArgumentError write_walkers(path, [walker, too_large]; append)
                    @test read(path) == original
                end
                write(path, replace(raw_frame, "iter=7" => "\"iter\" = 7"))
                @test read_single_walker(path).iter == 7
                for invalid in (replace(raw_frame, "iter=7" => "iter=4294967303"),
                                replace(raw_frame, "iter=7" => "iter=7 iter=8"),
                                replace(raw_frame, "iter=7" => "iter=7 {iter}=8"),
                                replace(raw_frame, "\nPd " => "\nPt "; count=1))
                    write(path, invalid)
                    @test_throws ArgumentError read_single_walker(path)
                    @test_throws ArgumentError read_walkers(path)
                end
            end
        end

        bad_schema = "atomic_lattice_bad_schema.extxyz"
        write(bad_schema, replace(raw_frame,
            "atomic_lattice_schema=2" => "atomic_lattice_schema=3"))
        @test_throws ArgumentError read_single_walker(bad_schema)
        rm(bad_schema, force=true)

        for key in (:freebird_walker, :atomic_lattice_schema,
                    :image_multiplicity, :energy_convention,
                    :ase_surface, :site_geometry_fingerprint,
                    :component_occupations, :energy, :iter)
            incomplete = deepcopy(frames[1])
            delete!(incomplete.data, key)
            @test_throws ArgumentError convert_system_to_walker(incomplete, true)
        end
        wrong_convention = deepcopy(frames[1])
        wrong_convention.data[:energy_convention] = "grand_H_v1"
        @test_throws ArgumentError convert_system_to_walker(
            wrong_convention, true)
        wrong_marker = deepcopy(frames[1])
        wrong_marker.data[:freebird_walker] = "AtomWalker"
        @test_throws ArgumentError convert_system_to_walker(wrong_marker, true)

        bad_geometry = "atomic_lattice_bad_geometry.extxyz"
        fingerprint = frames[1].data[:site_geometry_fingerprint]
        write(bad_geometry, replace(raw_frame,
            fingerprint => "fnv64=0000000000000000"))
        @test_throws ArgumentError read_single_walker(bad_geometry)
        rm(bad_geometry, force=true)

        bad_frame = "atomic_lattice_bad_frame.extxyz"
        frame_lines = split(raw_frame, '\n'; keepempty=true)
        first_atom = split(frame_lines[3])
        first_atom[4] = "0.25000000"
        frame_lines[3] = join(first_atom, ' ')
        write(bad_frame, join(frame_lines, '\n'))
        @test_throws ArgumentError read_single_walker(bad_frame)
        rm(bad_frame, force=true)

        write_single_walker(filename, walker, true)
        @test length(read_walkers(filename)) == 2
        rm(filename, force=true)

        mlattice_lattice = MLattice{1,SquareLattice}(
            supercell_dimensions=(2, 2, 1), cutoff_radii=[1.1])
        mlattice_walker = LatticeWalker(mlattice_lattice)
        quoted_filename = "quoted_mlattice_trajectory.csv"
        quoted_rows = DataFrame(iter=[0], energy=[0.0],
            configuration=[mlattice_lattice.components])
        FreeBird.FreeBirdIO.CSV.write(
            quoted_filename, quoted_rows; quotestrings=true)
        @test startswith(readline(quoted_filename), "\"iter\",\"energy\"")
        write_single_walker(quoted_filename, mlattice_walker, true)
        @test length(FreeBird.FreeBirdIO.CSV.File(quoted_filename)) == 2
        quoted_contents = read(quoted_filename, String)
        @test write_walkers(quoted_filename, LatticeWalker{1}[]; append=true) == quoted_filename
        @test read(quoted_filename, String) == quoted_contents
        rm(quoted_filename, force=true)

        mixed_filename = "mixed_lattice_trajectory.extxyz"
        write_walkers(mixed_filename, [mlattice_walker])
        original_contents = read(mixed_filename, String)
        @test_throws ArgumentError write_single_walker(
            mixed_filename, walker, true)
        @test read(mixed_filename, String) == original_contents
        rm(mixed_filename, force=true)

        write_walkers(mixed_filename, [walker])
        atomic_contents = read(mixed_filename, String)
        write_walkers(mixed_filename, LatticeWalker{1}[]; append=true)
        write_walkers(mixed_filename, LatticeWalker{1}[])
        @test read(mixed_filename, String) == atomic_contents
        @test_throws ArgumentError write_single_walker(
            mixed_filename, mlattice_walker, true)
        atom_walker = AtomWalker(
            FreeBirdIO.generate_random_starting_config(10.0, 1))
        @test_throws ArgumentError write_single_walker(
            mixed_filename, atom_walker, true)
        @test read(mixed_filename, String) == atomic_contents
        rm(mixed_filename, force=true)

        @testset "AtomicLattice detection leaves ordinary appends unchanged" begin
            mktempdir() do directory
                comments = ("This is an ordinary XYZ comment",
                            "A note about freebird_walker=AtomicLattice metadata",
                            "note={text freebird_walker=AtomicLattice here}",
                            "{run label=abc}=\"prior atomic_lattice_schema=1 component_occupations=1 " *
                            "site_geometry_fingerprint=2 energy_convention=3\"",
                            "freebird_walker=AtomWalker")
                for comment in comments, ordinary in (atom_walker, mlattice_walker)
                    path = joinpath(directory, "ordinary.xyz")
                    contents = "1\n$comment\nH 0 0 0\n"
                    write(path, contents)
                    write_single_walker(path, ordinary, true)
                    appended = read(path, String)
                    @test startswith(appended, contents)
                    @test sizeof(appended) > sizeof(contents)
                end
            end
        end

        if Sys.isunix() && applicable(isreadable, "")
            @testset "Write-only trajectories" begin
                mktempdir() do directory
                    for (name, item) in (("atoms.extxyz", atom_walker),
                                         ("lattice.csv", mlattice_walker),
                                         ("lattice.xyz", mlattice_walker),
                                         ("atomic.extxyz", walker))
                        path = joinpath(directory, name)
                        write_walkers(path, [item])
                        original = read(path)
                        check_empty = item isa LatticeWalker && endswith(name, "xyz")
                        chmod(path, 0o200)
                        try
                            isreadable(path) && continue  # privileged test process
                            if check_empty
                                @test_throws ArgumentError write_walkers(path, LatticeWalker{1}[])
                                @test write_walkers(path, LatticeWalker{1}[]; append=true) == path
                                if item === walker
                                    @test_throws ArgumentError write_single_walker(path, item, true)
                                end
                            else
                                write_single_walker(path, item, true)
                                @test filesize(path) > length(original)
                            end
                        finally
                            chmod(path, 0o600)
                        end
                        check_empty && @test read(path) == original
                    end
                end
            end
        end

        for contents in (
            replace(atomic_contents, "Lattice=" => "{run label}=trial Lattice="),
            replace(atomic_contents, "atomic_lattice_schema=2" => "atomic_lattice_schema = 2"),
            replace(atomic_contents, "freebird_walker=" => "[freebird_walker]=",
                    "energy_convention=" => "[energy_convention]="))
            write(mixed_filename, contents)
            @test read_single_walker(mixed_filename) isa LatticeWalker{1}
            write_walkers(mixed_filename, LatticeWalker{1}[])
            @test read(mixed_filename, String) == contents
            @test_throws ArgumentError write_single_walker(
                mixed_filename, atom_walker, true)
            @test_throws ArgumentError write_single_walker(
                mixed_filename, mlattice_walker, true)
            @test read(mixed_filename, String) == contents
            write_single_walker(mixed_filename, walker, true)
            @test length(read_walkers(mixed_filename)) == 2
            @test all(w -> w isa LatticeWalker{1}, read_walkers(mixed_filename))
            rm(mixed_filename, force=true)
        end

        write_single_walker(mixed_filename, atom_walker)
        atom_contents = read(mixed_filename, String)
        @test_throws ArgumentError write_single_walker(
            mixed_filename, walker, true)
        @test read(mixed_filename, String) == atom_contents
        rm(mixed_filename, force=true)

        multi = AtomicLattice{2,SquareLattice}(
            lattice_atom="Pd",
            supercell_dimensions=(4, 4, 1),
            lattice_constant=3.947,
            periodicity=(true, true, false),
            adsorbate_atoms=["O", "H"],
            coverage=0.0,
            num_nearest_neighbors=2,
            type_of_sites=["hollow"])
        multi.components[1][[1, 6]] .= true
        multi.components[2][[3, 12, 16]] .= true
        multi_walker = LatticeWalker(multi; energy=-2.0u"eV", iter=9)
        mismatched = deepcopy(walker)
        mismatched.configuration = multi
        multi_filename = "atomic_lattice_multispecies.traj.extxyz"
        @test_throws ArgumentError write_single_walker(multi_filename, mismatched, false)
        write_single_walker(multi_filename, multi_walker, false)
        @test_throws ArgumentError write_single_walker(multi_filename, walker, true)

        multi_frames = read_configs(multi_filename)
        @test multi_frames[1].data[:component_occupations] ==
              "bits=1000010000000000;bits=0010000000010001"
        multi_restored = read_single_walker(multi_filename)
        @test multi_restored isa LatticeWalker{2}
        @test multi_restored.configuration isa AtomicLattice{2,SquareLattice}
        @test multi_restored.configuration.adsorbate_atoms == ["O", "H"]
        @test multi_restored.configuration.components == multi.components
        @test multi_restored.energy == multi_walker.energy
        @test multi_restored.iter == multi_walker.iter
        rm(multi_filename, force=true)

        triangular = AtomicLattice{1,TriangularLattice}(
            lattice_atom="Pd", surface=:fcc111,
            supercell_dimensions=(3, 3, 2), lattice_constant=3.947,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            coverage=0.0, num_nearest_neighbors=1,
            image_multiplicity=true,
            type_of_sites=["fcc"])
        triangular.components[1][[1, 5, 9]] .= true
        triangular_filename = "atomic_lattice_fcc111.traj.extxyz"
        write_single_walker(triangular_filename, LatticeWalker(triangular), false)
        triangular_restored = read_single_walker(triangular_filename)
        @test triangular_restored.configuration isa AtomicLattice{1,TriangularLattice}
        @test triangular_restored.configuration.surface == :fcc111
        @test triangular_restored.configuration.image_multiplicity
        @test triangular_restored.configuration.components == triangular.components
        rm(triangular_filename, force=true)

        for (c, count) in ((4.8, 0), (nothing, 1))
            hcp = AtomicLattice{1,TriangularLattice}(
                lattice_atom="Ti", surface=:hcp0001,
                supercell_dimensions=(2, 2, 2), lattice_constant=2.95,
                lattice_constant_c=c, periodicity=(true, true, false),
                adsorbate_atoms=["H"], components=[count],
                num_nearest_neighbors=0, type_of_sites=["hcp"])
            mktempdir() do directory
                path = joinpath(directory, "hcp.extxyz")
                write_single_walker(path, LatticeWalker(hcp), false)
                restored = read_single_walker(path).configuration
                @test restored.surface == :hcp0001
                @test restored.lattice_constant_c === c
                @test isempty(restored.cutoff_radii)
                @test restored.components == hcp.components
            end
        end

        for (surface, geometry, atom, a, c, height) in (
                (:fcc100, SquareLattice, "Pd", 3.947123456789123,
                 nothing, 1.123456789123),
                (:fcc100, SquareLattice, "Pd", 10000.123456789,
                 nothing, 1.0),
                (:hcp10m10, GenericLattice, "Ti", 2.95123456789123,
                 4.80123456789123, 1.123456789123))
            lattice = AtomicLattice{1,geometry}(
                lattice_atom=atom, surface=surface,
                supercell_dimensions=(2, 4, 3), lattice_constant=a,
                lattice_constant_c=c, periodicity=(true, true, false),
                adsorbate_atoms=["H"], components=[1],
                num_nearest_neighbors=0, type_of_sites=["ontop"],
                adsorbate_height=height)
            mktempdir() do directory
                filename = joinpath(directory, "precision.extxyz")
                walker = LatticeWalker(lattice)
                write_single_walker(filename, walker, false)
                for append in (false, true)
                    append && write_single_walker(filename, walker, true)
                    restored = last(read_walkers(filename)).configuration
                    @test restored.lattice_constant == a
                    @test restored.lattice_constant_c == c
                    @test restored.adsorbate_height == height
                    @test restored.all_sites == lattice.all_sites
                    @test restored.components == lattice.components
                end
            end
        end

        for (surface, geometry, atom, expected_sites) in (
                (:diamond100, SquareLattice, "C", 12),
                (:hcp10m10, GenericLattice, "Ti", 6))
            lattice = AtomicLattice{1,geometry}(
                lattice_atom=atom, surface=surface,
                supercell_dimensions=(3, 4, 3), lattice_constant=4.0,
                periodicity=(true, true, false), adsorbate_atoms=["H"],
                components=[2], num_nearest_neighbors=1,
                type_of_sites=["ontop"])
            mktempdir() do directory
                filename = joinpath(directory, "ontop.extxyz")
                walker = LatticeWalker(lattice; energy=-0.25u"eV", iter=3)
                write_single_walker(filename, walker, false)
                restored = read_single_walker(filename)
                @test num_sites(restored.configuration) == expected_sites
                @test restored.configuration.all_sites == lattice.all_sites
                @test restored.configuration.components == lattice.components
                @test restored.configuration.neighbors == lattice.neighbors
                @test restored.energy == walker.energy
                @test restored.iter == walker.iter
            end
        end

        large_cell = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", surface=:fcc100,
            supercell_dimensions=(2, 2, 1), lattice_constant=1e9,
            periodicity=(true, true, false), adsorbate_atoms=["O"],
            components=[1], num_nearest_neighbors=0,
            type_of_sites=["hollow"])
        large_cell_filename = "atomic_lattice_large_cell.extxyz"
        large_cell_walker = LatticeWalker(
            large_cell; energy=-0.25u"eV", iter=4)
        write_single_walker(large_cell_filename, large_cell_walker, false)
        large_cell_restored = read_single_walker(large_cell_filename)
        @test large_cell_restored.configuration.components == large_cell.components
        @test large_cell_restored.configuration.all_sites == large_cell.all_sites
        @test large_cell_restored.energy == large_cell_walker.energy
        @test large_cell_restored.iter == large_cell_walker.iter
        rm(large_cell_filename, force=true)
    end
end
