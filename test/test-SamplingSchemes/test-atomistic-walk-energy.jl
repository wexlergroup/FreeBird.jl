# The canonical displacement kernels that carry a walker's energy by single-atom differences
# (`MC_random_walk!` for Lennard-Jones parameters, with and without a surface, and the
# displacement branch of `MC_mixed_moves!`) evaluate the whole energy at the end of a walk
# that accepted a move and test the ceiling again on that value. A run starts from uniform
# positions, where overlapping atoms give energies many orders of magnitude above 1 eV. A
# sum formed there is rounded at the spacing of floating-point numbers at that magnitude,
# and a walker that descends by differences alone keeps that rounding in its stored energy
# and passes it to its clones.
#
# Every assertion is an exact contract and needs no calibration: after a walk that accepted
# a move, the stored energy is the value `interacting_energy` returns for the stored
# configuration plus the frozen part, whatever the trajectory, so nothing here depends on
# the Julia version. Every walker below carries a nonzero frozen part: the energy of the
# frozen surface, or a constant set by hand as a walker read from a file can carry.
@testset "Canonical walks store the energy of the walked configuration" begin
    using Random

    we_open = 1.0e30u"eV"                       # a ceiling far above every energy below
    we_lj = LJParameters(epsilon=0.01, sigma=2.0, cutoff=1.8, shift=true)
    # adsorbates above a frozen four-atom surface whose atoms interact: periodic in the
    # plane, open along z
    we_box = [[8.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 10.0]]u"Å"
    we_pbc = (true, true, false)
    we_surface() = AtomWalker(FastSystem(atomic_system(
        [:H => [2.0, 2.0, 1.0]u"Å", :H => [4.5, 2.0, 1.0]u"Å",
         :H => [2.0, 4.5, 1.0]u"Å", :H => [4.5, 4.5, 1.0]u"Å"], we_box, we_pbc)); freeze_species=[:H])
    # components: adsorbate, surface (pairs 1-1, 1-2, 2-2)
    we_cps = CompositeParameterSets(2, [we_lj,
                                        LJParameters(epsilon=0.02, sigma=2.0, cutoff=1.8, shift=true),
                                        we_lj])
    we_ads(xyz) = AtomWalker{1}(FastSystem(atomic_system([:H => p * u"Å" for p in xyz], we_box, we_pbc)))
    we_sf_ls(walkers) = LJSurfaceWalkers(walkers, we_cps, we_surface(); assign_energy=true,
                                         compute_frozen_energy=true)
    we_sf_whole(at, ls) = interacting_energy(at.configuration, ls.potential, at.list_num_par, at.frozen,
                                             ls.surface.configuration) + at.energy_frozen_part
    # the same atoms in a periodic cube, no surface
    we_cube = [[8.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 8.0]]u"Å"
    we_free(xyz) = AtomWalker(FastSystem(atomic_system([:Ar => p * u"Å" for p in xyz], we_cube, (true, true, true))))
    we_whole(at) = interacting_energy(at.configuration, we_lj, at.list_num_par, at.frozen) + at.energy_frozen_part
    function we_cube_ls(walkers)
        ls = LJAtomWalkers(walkers, we_lj)
        for w in ls.walkers                     # a frozen part of 0.125 eV, set by hand
            w.energy_frozen_part = 0.125u"eV"
            w.energy += 0.125u"eV"
        end
        return ls
    end
    # two atoms r apart along x and a third well away, all within range of the surface
    we_pair(r) = [[3.0, 3.0, 3.0], [3.0 + r, 3.0, 3.0], [6.0, 5.0, 4.0]]

    # the three kernels: each case returns the walker, its walk and its whole energy
    function we_surface_case(xyz)
        ls = we_sf_ls([we_ads(xyz)])
        at = ls.walkers[1]
        return at, (n, step, emax) -> MC_random_walk!(n, at, ls.potential, step, emax, ls.surface),
               () -> we_sf_whole(at, ls)
    end
    function we_lj_case(xyz)
        ls = we_cube_ls([we_free(xyz)])
        at = ls.walkers[1]
        return at, (n, step, emax) -> MC_random_walk!(n, at, we_lj, step, emax), () -> we_whole(at)
    end
    function we_mixed_case(xyz)
        ls = we_cube_ls([we_free(xyz)])
        at = ls.walkers[1]
        return at, (n, step, emax) -> MC_mixed_moves!(n, at, we_lj, step, emax, [1, 0]), () -> we_whole(at)
    end
    we_kernels = [("random walk with a surface", we_surface_case),
                  ("random walk, Lennard-Jones parameters", we_lj_case),
                  ("mixed moves, displacements", we_mixed_case)]

    @testset "a walk from overlapping atoms: $name, r = $r Å" for (name, mk) in we_kernels, r in (0.05, 0.1, 0.3)
        Random.seed!(8201)
        at, walk, whole = mk(we_pair(r))
        @test at.energy == whole()              # the assigned energy is the whole energy
        @test at.energy > 1.0e8u"eV"
        @test at.energy_frozen_part != 0.0u"eV"
        accept, rate, _ = walk(64, 0.5, we_open)
        @test accept
        @test rate > 0
        @test at.energy == whole()
    end

    @testset "the ceiling is tested on the whole energy: $name" for (name, mk) in we_kernels
        Random.seed!(8202)
        at, walk, whole = mk(we_pair(2.5))
        e = whole()
        at.energy = e - 1.0u"eV"                # a stored energy 1 eV too low
        ceiling = e - 0.5u"eV"                  # between the stored and the whole energy
        accept, rate, _ = walk(8, 1.0e-6, ceiling)
        @test rate == 1                         # every move passed on the carried energy
        @test !accept                           # the whole energy is not below the ceiling
        @test at.energy == whole()
        @test !FreeBird.SamplingSchemes._unmoved_clone_below(accept, rate, at.energy, ceiling)
        # a whole energy equal to the ceiling is not below it: the same walk from the same
        # seed, under a ceiling set to the whole energy it ends on
        Random.seed!(8202)
        at, walk, whole = mk(we_pair(2.5))
        walk(8, 1.0e-6, we_open)
        e_end = whole()
        Random.seed!(8202)
        at, walk, whole = mk(we_pair(2.5))
        at.energy = e_end - 1.0u"eV"
        accept, rate, _ = walk(8, 1.0e-6, e_end)
        @test rate == 1
        @test whole() == e_end
        @test !accept
    end

    @testset "a walk of no moves leaves the walker as it was: $name" for (name, mk) in we_kernels
        at, walk, whole = mk(we_pair(2.5))
        at.energy = whole() - 1.0u"eV"
        before = (at.energy, copy(position(at.configuration, :)))
        accept, rate, _ = walk(0, 0.5, we_open)
        @test !accept
        @test (at.energy, position(at.configuration, :)) == before
    end

    # live sets of six walkers with distinct energies, the first far above the rest, so that
    # the first move of a clone of any other walker passes under the ceiling
    we_seps = [1.6, 1.9, 2.1, 2.3, 2.5, 2.7]
    we_dimer(r) = we_free([[3.0, 3.0, 3.0], [3.0 + r, 3.0, 3.0]])
    we_steps = [
        ("surface step", () -> we_sf_ls([we_ads([[2.0, 2.0, 1.0 + d]]) for d in we_seps]),
         MCRandomWalkClone(), (w, ls) -> we_sf_whole(w, ls)),
        ("step for AtomWalkers", () -> we_cube_ls([we_dimer(r) for r in we_seps]),
         MCRandomWalkClone(), (w, ls) -> we_whole(w)),
        ("mixed-moves step", () -> we_cube_ls([we_dimer(r) for r in we_seps]),
         MCMixedMoves(1, 0), (w, ls) -> we_whole(w)),
    ]
    @testset "a canonical step pushes a clone with its whole energy: $name" for (name, mk, routine, whole) in we_steps
        Random.seed!(8203)
        ls = mk()
        for w in ls.walkers
            w.energy -= 1.0e-6u"eV"             # every stored energy 1e-6 eV too low
        end
        ceiling = maximum(w.energy for w in ls.walkers)
        p = NestedSamplingParameters(mc_steps=8, step_size=0.05, initial_step_size=0.05, allowed_fail_count=1000)
        out = FreeBird.SamplingSchemes.nested_sampling_step!(ls, p, routine)
        @test out[2] == ceiling
        @test p.fail_count == 0                 # the clone moved
        @test length(ls.walkers) == 6
        clone = ls.walkers[end]
        @test clone.energy == whole(clone, ls)
        @test clone.energy < ceiling
    end

    @testset "a canonical run from uniform starts ends on whole energies" begin
        Random.seed!(8204)
        walkers = [we_ads([[8.0 * rand(), 8.0 * rand(), 1.0 + 9.0 * rand()] for _ in 1:8]) for _ in 1:64]
        ls = we_sf_ls(walkers)
        @test maximum(w.energy for w in ls.walkers) > 1.0e3u"eV"
        p = NestedSamplingParameters(mc_steps=256, step_size=0.5, initial_step_size=0.5, allowed_fail_count=1000)
        save = SaveEveryN(df_filename="_walk_energy.csv", wk_filename="_walk_energy.traj.extxyz",
                          ls_filename="_walk_energy.ls.extxyz", n_traj=10^9, n_snap=10^9, n_info=10^9)
        df, ls, p = nested_sampling(ls, p, 640, MCRandomWalkClone(), save)
        for f in ("_walk_energy.csv", "_walk_energy.traj.extxyz", "_walk_energy.ls.extxyz")
            rm(f, force=true)
        end
        @test df.emax[end] < 1.0                # ten nats of compression, far below the starts
        @test all(w -> w.energy == we_sf_whole(w, ls), ls.walkers)
    end
end
