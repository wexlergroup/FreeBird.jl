struct ExternalNVTHamiltonian <: ClassicalHamiltonian end
FreeBird.SamplingSchemes.nvt_monte_carlo(::MCNewSample, ::AbstractLattice,
    ::ExternalNVTHamiltonian, ::Float64, ::Int, ::Int) = :external
FreeBird.SamplingSchemes.monte_carlo_sampling(::MCNewSample, ::AbstractLattice,
    ::ExternalNVTHamiltonian, ::MetropolisMCParameters) = :external

struct PhaseOnlyHamiltonian <: ClassicalHamiltonian
    seeds::Vector{Int}
end
FreeBird.AbstractHamiltonians._coupling_type(::PhaseOnlyHamiltonian) = typeof(0.0u"eV")
FreeBird.EnergyEval.interacting_energy(::AbstractLattice, ::PhaseOnlyHamiltonian) = 0.0u"eV"

function FreeBird.SamplingSchemes.nvt_monte_carlo(::MCNewSample, lattice::AbstractLattice,
        h::PhaseOnlyHamiltonian, ::Float64, steps::Int, seed::Int)
    push!(h.seeds, seed)
    return zeros(steps), fill(lattice, steps), steps
end
function FreeBird.SamplingSchemes.nvt_monte_carlo(::MCNewSample, lattice::AbstractLattice,
        h::SiteFieldLatticeHamiltonian{PhaseOnlyHamiltonian}, ::Float64, steps::Int, seed::Int; kb)
    push!(h.base.seeds, seed)
    return fill(kb, steps), fill(lattice, steps), steps
end

struct VerbosePhaseHamiltonian <: ClassicalHamiltonian
    seeds::Vector{Int}
end
function FreeBird.SamplingSchemes.nvt_monte_carlo(::MCNewSample, lattice::AbstractLattice,
        h::VerbosePhaseHamiltonian, ::Float64, steps::Int, seed::Int; verbose=false)
    push!(h.seeds, seed)
    return zeros(steps), fill(lattice, steps), steps
end

@testset "nvt_monte_carlo.jl tests" begin

    @testset "MCMetropolisMCParameters struct tests" begin
        # Basic tests
        params = MetropolisMCParameters(
            [1.0, 2.0, 3.0],
            equilibrium_steps=100,
            sampling_steps=200,
            step_size=0.1,
            step_size_up=0.2,
            accept_range=(0.3, 0.4)
        )

        @test params.temperatures == [1.0, 2.0, 3.0]
        @test params.equilibrium_steps == 100
        @test params.sampling_steps == 200
        @test params.step_size == 0.1
        @test params.step_size_up == 0.2
        @test params.accept_range == (0.3, 0.4)
    end
    @testset "nvt_monte_carlo function tests" begin
        
        # Setup
        lattice = SLattice{SquareLattice}(
                supercell_dimensions=(2, 1, 1),
                components=[[true, false]]
            )
        
        ham = GenericLatticeHamiltonian(-0.04, [-0.01, -0.0025], u"eV")

        mc_routine = MCNewSample()

        @testset "Basic functionality" begin

            energies, configs, accepted = nvt_monte_carlo(mc_routine, lattice, ham, 300.0, 100, 42)

            @test length(energies) == 100
            @test length(configs) == 100
            @test 0 ≤ accepted ≤ 100
            @test all(isfinite, energies)
        end
    
        @testset "Temperature effects" begin

            energies_cold, _, accepted_cold = nvt_monte_carlo(mc_routine, lattice, ham, 1.0, 50, 42)
            energies_hot, _, accepted_hot = nvt_monte_carlo(mc_routine, lattice, ham, 1000.0, 50, 42)

            @test std(energies_cold) ≤ std(energies_hot)
            @test accepted_cold ≤ accepted_hot
        end
    
        @testset "Conservation & Reproducibility" begin

            energies1, configs1, accepted1 = nvt_monte_carlo(mc_routine, lattice, ham, 300.0, 50, 42)
            energies2, configs2, accepted2 = nvt_monte_carlo(mc_routine, lattice, ham, 300.0, 50, 42)

            @test all(sum(c.components[1]) == sum(lattice.components[1]) for c in configs1)
            @test energies1 == energies2
            @test accepted1 == accepted2
        end
    end

    @testset "AtomicLattice Python-calculator snapshots are independent" begin
        lattice = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd",
            supercell_dimensions=(2, 2, 1),
            lattice_constant=3.947,
            periodicity=(true, true, false),
            adsorbate_atoms=["O"],
            coverage=0.25,
            num_nearest_neighbors=2,
            type_of_sites=["hollow"])
        ase_lj = FreeBird.EnergyEval.pyimport(
            "ase.calculators.lj").LennardJones()
        calc = PyMLPotential(
            FreeBird.AbstractPotentials.ASEcalculator(ase_lj))

        energies, configs, accepted = nvt_monte_carlo(
            MCNewSample(), lattice, calc, 300.0, Int64(5), Int64(42))

        @test length(energies) == 5
        @test all(isfinite, energies)
        @test 0 <= accepted <= 5
        @test all(!FreeBird.AbstractWalkers.pyis(
            lattice.ase_lattice, config.ase_lattice) for config in configs)
        @test all(!FreeBird.AbstractWalkers.pyis(
            configs[i].ase_lattice, configs[j].ase_lattice)
            for i in eachindex(configs) for j in (i + 1):length(configs))

        classical = GenericLatticeHamiltonian(
            -0.04, [-0.01, -0.0025], u"eV")
        @test_throws ArgumentError nvt_monte_carlo(
            MCNewSample(), lattice, classical, -1.0, Int64(2), Int64(42))
        @test_throws ArgumentError nvt_monte_carlo(
            MCNewSample(), lattice, classical, 300.0, Int64(-1), Int64(42))
        @test_throws ArgumentError nvt_monte_carlo(
            MCNewSample(), lattice, classical, 300.0, Int64(2), Int64(42);
            kb=0.0)
        for model in (classical, calc)
            @test_throws ArgumentError nvt_monte_carlo(
                MCNewSample(), lattice, model, nextfloat(0.0), Int64(2), Int64(42))
            @test_throws ArgumentError nvt_monte_carlo(
                MCNewSample(), lattice, model, 300.0, Int64(2), Int64(42);
                kb=floatmax(Float64))
            invalid_thermal = MetropolisMCParameters(
                [300.0, nextfloat(0.0)]; equilibrium_steps=0, sampling_steps=2)
            @test_throws ArgumentError monte_carlo_sampling(
                MCNewSample(), lattice, model, invalid_thermal)
        end

        zero_eq = MetropolisMCParameters(
            [300.0]; equilibrium_steps=0, sampling_steps=3,
            random_seed=42)
        # Roundoff in the mean of three 0.1 values can make the heat capacity nonzero.
        constant = GenericLatticeHamiltonian(0.1, zeros(2), u"eV")
        means, _, cvs, _ = monte_carlo_sampling(MCNewSample(), lattice, constant, zero_eq)
        @test means == [0.1]
        @test cvs == [0.0]

        external = ExternalNVTHamiltonian()
        @test nvt_monte_carlo(MCNewSample(), lattice, external, 300.0, 5, 42) == :external
        @test monte_carlo_sampling(MCNewSample(), lattice, external, zero_eq) == :external
        @testset "External NVT phase methods" begin
            phases = MetropolisMCParameters([200.0, 300.0]; equilibrium_steps=2,
                                            sampling_steps=5, random_seed=42)
            for model in (PhaseOnlyHamiltonian(Int[]), VerbosePhaseHamiltonian(Int[]))
                monte_carlo_sampling(MCNewSample(), lattice, model, phases)
                @test model.seeds == [42, 43, 44, 45]
                @test_throws ArgumentError monte_carlo_sampling(
                    MCNewSample(), lattice, model, phases; kb=0.1)
            end

            field = SiteFieldLatticeHamiltonian(PhaseOnlyHamiltonian(Int[]),
                                                zeros(num_sites(lattice)), u"eV")
            means, _, _, _ = monte_carlo_sampling(MCNewSample(), lattice, field, zero_eq)
            @test means == [8.617333262e-5]
            empty!(field.base.seeds)
            means, _, _, _ = monte_carlo_sampling(MCNewSample(), lattice, field, phases; kb=0.1)
            @test field.base.seeds == [42, 43, 44, 45]
            @test means == [0.1, 0.1]
        end

        zero_energies, zero_configs, zero_cvs, zero_rates =
            monte_carlo_sampling(MCNewSample(), lattice, calc, zero_eq)
        @test length(zero_energies) == 1
        @test length(zero_configs) == 1
        @test all(isfinite, zero_energies)
        @test all(isfinite, zero_cvs)
        @test all(rate -> 0.0 <= rate <= 1.0, zero_rates)

        multi = AtomicLattice{2,SquareLattice}(
            lattice_atom="Pd",
            supercell_dimensions=(2, 2, 1),
            lattice_constant=3.947,
            periodicity=(true, true, false),
            adsorbate_atoms=["O", "H"],
            components=[1, 1],
            num_nearest_neighbors=2,
            type_of_sites=["hollow"])
        multi_energies, multi_configs, _ = nvt_monte_carlo(
            MCNewSample(), multi, calc, 300.0, Int64(5), Int64(43))
        @test length(multi_energies) == 5
        @test all(isfinite, multi_energies)
        @test all(occupied_site_count(config) == [1, 1]
                  for config in multi_configs)
        @test all(all(sum(component[site] for component in config.components) <= 1
                      for site in 1:num_sites(config)) for config in multi_configs)

        empty_lattice = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd", supercell_dimensions=(2, 2, 1),
            lattice_constant=3.947, periodicity=(true, true, false),
            adsorbate_atoms=["O"], coverage=0.0,
            num_nearest_neighbors=0, type_of_sites=["hollow"])
        calculator = FreeBird.EnergyEval.pyimport("unittest.mock").Mock()
        calculator.get_potential_energy.return_value = 4.0
        counting_calc = PyMLPotential(FreeBird.AbstractPotentials.ASEcalculator(calculator))
        null_energies, null_configs, null_accepted = nvt_monte_carlo(
            MCNewSample(), empty_lattice, counting_calc, 300.0,
            Int64(5), Int64(44))
        @test FreeBird.EnergyEval.pyconvert(Int, calculator.get_potential_energy.call_count) == 1
        @test null_accepted == 5
        @test all(==(null_energies[1]), null_energies)
        @test all(iszero(occupied_site_count(config)[1])
                  for config in null_configs)
    end
end

@testset "nvt Monte Carlo atomistic version" begin
    @testset "nvt_monte_carlo_atomistic function tests" begin
        initial_config = FreeBirdIO.generate_random_starting_config(562.5, 2)
        at_init = AtomWalker(initial_config)

        lj = LJParameters(epsilon=0.1, sigma=2.5)

        # Metropolis Monte Carlo
        ats = LJAtomWalkers([at_init], lj)
        at = deepcopy(ats.walkers[1])

        cell_vec = at.configuration.cell.cell_vectors
        cell_volume = cell_vec[1][1] * cell_vec[2][2] * cell_vec[3][3]
        cell_size = cbrt(cell_volume).val

        # N = 4
        temperatures = collect(1000.0:-100:500.0)
        num_equilibration_steps = 1_000
        num_sampling_steps = 1_000
        step_size = cell_size / 50

        mc_params = MetropolisMCParameters(
            temperatures,
            equilibrium_steps=num_equilibration_steps,
            sampling_steps=num_sampling_steps,
            step_size=step_size,
            step_size_up=1.0,
            accept_range=(0.5,0.5)
        )

        mc_routine = MCRandomWalkMaxE()

        mc_energies, mc_ls, mc_cvs, acceptance_rates = monte_carlo_sampling(mc_routine, at, lj, mc_params)

        @test length(mc_energies) == length(temperatures)
        @test length(mc_ls.walkers) == length(temperatures)
        @test length(mc_cvs) == length(temperatures)
        @test length(acceptance_rates) == length(temperatures)

        @test all(isfinite, mc_energies)
        @test all(isfinite, mc_cvs)

        @test all(0 ≤ x ≤ 1 for x in acceptance_rates)

    end

    @testset "nvt Monte Carlo lattice version" begin
        lattice = SLattice{SquareLattice}(
            supercell_dimensions=(2, 2, 1),
            components=[[1,2]]
        )

        ham = GenericLatticeHamiltonian(-0.04, [-0.01, -0.0025], u"eV")

        mc_routine = MCNewSample()

        # Metropolis Monte Carlo
        energies, configs, accepted = nvt_monte_carlo(mc_routine, lattice, ham, 300.0, 100, 42)

        @test length(energies) == 100
        @test length(configs) == 100
        @test 0 ≤ accepted ≤ 100
        @test all(isfinite, energies)

        initial_lattice = SLattice{SquareLattice}(
            supercell_dimensions=(2, 2, 1),
            components=[[1,2]]
        )

        temperatures = collect(1000.0:-100:500.0)
        num_equilibration_steps = 1_000
        num_sampling_steps = 1_000

        mc_params = MetropolisMCParameters(
            temperatures,
            equilibrium_steps=num_equilibration_steps,
            sampling_steps=num_sampling_steps,
            step_size=0.1,
            step_size_up=0.2,
            accept_range=(0.3, 0.4)
        )

        mc_energies, mc_configs, mc_cvs, acceptance_rates = monte_carlo_sampling(mc_routine, initial_lattice, ham, mc_params)

        @test length(mc_energies) == length(temperatures)
        @test length(mc_configs) == length(temperatures)
        @test length(mc_cvs) == length(temperatures)
        @test length(acceptance_rates) == length(temperatures)

        @test all(isfinite, mc_energies)
        @test all(isfinite, mc_cvs)

        @test all(0 ≤ x ≤ 1 for x in acceptance_rates)

    end
end
@testset "NVT MC loop hardening (aliasing, null moves, phase seeding)" begin
    # Shared fixture: a 4-atom periodic LJ walker in a 10 A cubic box.
    # Calibration ledger: null-move surplus (accepted - changepoints)/n on
    #   MCMixedMoves(5, 1), n = 2000, T = 300 K, seeds 777/778/779: measured
    #   0.0435, 0.0380, 0.0435 (accepted identity swaps only; expectation
    #   (1/6)*(1/4) ~ 0.042, binomial sigma ~ 0.0045). The historical
    #   double-draw loop adds null moves at 5/36 ~ 0.139 on top, landing near
    #   0.146. Gate: surplus <= 0.09, over 10 sigma above the measured band's
    #   ceiling and over 12 sigma below the defect value.
    hardening_box = [[10.0u"Å", 0u"Å", 0u"Å"],
                     [0u"Å", 10.0u"Å", 0u"Å"],
                     [0u"Å", 0u"Å", 10.0u"Å"]]
    hardening_coords = [:H => [0.2, 0.2, 0.2], :H => [0.7, 0.3, 0.4],
                        :H => [0.3, 0.7, 0.6], :H => [0.6, 0.6, 0.3]]
    hardening_at = AtomWalker(FastSystem(periodic_system(hardening_coords, hardening_box, fractional=true)))
    hardening_lj = LJParameters(epsilon=0.1, sigma=2.5, cutoff=3.0, shift=true)

    # State-changing acceptances, counted from the stored snapshots
    function count_changepoints(configs, at_start)
        prev = at_start.configuration.position
        n = 0
        for c in configs
            if c.configuration.position != prev
                n += 1
            end
            prev = c.configuration.position
        end
        return n
    end

    @testset "Stored trajectory snapshots are independent (MCRandomWalkMaxE)" begin
        energies, configs, accepted = nvt_monte_carlo(
            MCRandomWalkMaxE(), deepcopy(hardening_at), hardening_lj, 300.0, 200, 0.4, 4242)
        @test 0 < accepted < 200
        # Distinct objects, not one aliased walker repeated
        @test all(configs[i] !== configs[j] for i in 1:20 for j in (i + 1):20)
        # The stored trajectory actually varies
        @test any(configs[i].configuration.position != configs[end].configuration.position for i in 1:199)
        # Each snapshot's energy field matches a from-scratch recompute of its
        # own configuration (incremental-accumulation drift class)
        for i in (1, 50, 100, 150, 200)
            E_re = interacting_energy(configs[i].configuration, hardening_lj,
                                      configs[i].list_num_par, configs[i].frozen) +
                   configs[i].energy_frozen_part
            @test isapprox(configs[i].energy, E_re; atol=1e-9u"eV")
            @test configs[i].energy == energies[i]
        end
        # Walk-only path: every acceptance changes the configuration, exactly
        @test accepted == count_changepoints(configs, hardening_at)
    end

    @testset "Null-move accounting (MCMixedMoves single channel draw)" begin
        n_steps = 2000
        energies, configs, accepted = nvt_monte_carlo(
            MCMixedMoves(5, 1), deepcopy(hardening_at), hardening_lj, 300.0, n_steps, 0.4, 777)
        # Accepted identity swaps (same atom drawn twice in the swap channel)
        # are the only legal accepted-without-change steps; the historical
        # double-draw loop added a 5/36 null-move channel on top. See the
        # calibration ledger above.
        surplus = (accepted - count_changepoints(configs, hardening_at)) / n_steps
        @test 0.0 <= surplus <= 0.09
        @test all(configs[i] !== configs[j] for i in 1:20 for j in (i + 1):20)
        for i in (1, 1000, 2000)
            @test configs[i].energy == energies[i]
        end
    end

    @testset "Equilibration and production streams are independent" begin
        # Lattice driver wiring: the production leg must reproduce an explicit
        # nvt_monte_carlo call seeded with random_seed + 1 from the
        # equilibration end configuration
        lattice = SLattice{SquareLattice}(supercell_dimensions=(2, 2, 1), components=[[1, 2]])
        ham = GenericLatticeHamiltonian(-0.04, [-0.01, -0.0025], u"eV")
        seed = 4242
        params = MetropolisMCParameters([300.0];
            equilibrium_steps=60, sampling_steps=80, random_seed=seed)
        d_energies, d_configs, d_cvs, d_rates = monte_carlo_sampling(MCNewSample(), lattice, ham, params)
        eq_e, eq_c, eq_acc = nvt_monte_carlo(MCNewSample(), lattice, ham, 300.0, 60, seed)
        pr_e, pr_c, pr_acc = nvt_monte_carlo(MCNewSample(), eq_c[end], ham, 300.0, 80, seed + 1)
        @test d_energies[1] == mean(pr_e)
        @test d_rates[1] == pr_acc / 80

        # Replay equilibration and production with each energy model.
        atomic = AtomicLattice{1,SquareLattice}(
            lattice_atom="Pd",
            supercell_dimensions=(2, 2, 1),
            lattice_constant=3.947,
            periodicity=(true, true, false),
            adsorbate_atoms=["O"],
            components=[1],
            num_nearest_neighbors=2,
            type_of_sites=["hollow"])
        ase_lj = FreeBird.EnergyEval.pyimport(
            "ase.calculators.lj").LennardJones()
        calc = PyMLPotential(
            FreeBird.AbstractPotentials.ASEcalculator(ase_lj))
        atomic_params = MetropolisMCParameters([300.0];
            equilibrium_steps=12, sampling_steps=16, random_seed=seed)
        for model in (ham, calc)
            means, states, cvs, rates = monte_carlo_sampling(MCNewSample(), atomic, model, atomic_params)
            _, warmup, _ = nvt_monte_carlo(MCNewSample(), atomic, model, 300.0, 12, seed)
            samples, frames, accepted = nvt_monte_carlo(
                MCNewSample(), last(warmup), model, 300.0, 16, seed + 1)
            @test only(means) ≈ mean(samples) rtol=8 * eps(Float64)
            @test only(states).components == last(frames).components
            @test only(rates) == accepted / 16
            @test isapprox(only(cvs), var(BigFloat.(samples)) / (8.617333262e-5 * 300.0^2);
                           rtol=8 * eps(Float64), atol=0.0)
        end

        @testset "AtomicLattice temperature streams" begin
            # Repeating a block of swaps on two equivalent sites always undoes it.
            two = AtomicLattice{1,SquareLattice}(
                lattice_atom="Pd", supercell_dimensions=(2, 1, 2),
                lattice_constant=3.947, periodicity=(true, true, false),
                adsorbate_atoms=["H"], components=[[true, false]],
                num_nearest_neighbors=0, type_of_sites=["ontop"])
            flat = GenericLatticeHamiltonian(0.0, Float64[], u"eV")
            @testset "Heat capacity is invariant at fixed energy gap over kBT" begin
                for t in (1.0, 1e-200, 1e200, 1e307)
                    field = SiteFieldLatticeHamiltonian(flat, [0.0, t]u"eV")
                    params = MetropolisMCParameters([t]; equilibrium_steps=0,
                                                    sampling_steps=200, random_seed=42)
                    means, _, cvs, _ = monte_carlo_sampling(
                        MCNewSample(), two, field, params; kb=1.0)
                    high = round(Int, 200 * (only(means) / t))
                    @test 0 < high < 200
                    @test only(cvs) ≈ high * (200 - high) / (200 * 199)
                end
            end

            @testset "Heat capacity is independent of the energy zero" begin
                gap = eps(1000.0)
                params = MetropolisMCParameters([gap]; equilibrium_steps=0,
                                                sampling_steps=200, random_seed=42)
                for offset in (0.0, -1000.0)
                    base = GenericLatticeHamiltonian(offset, Float64[], u"eV")
                    field = SiteFieldLatticeHamiltonian(base, [0.0, gap]u"eV")
                    _, states, _ = nvt_monte_carlo(
                        MCNewSample(), two, field, gap, 200, params.random_seed + 1; kb=1.0)
                    high = count(state -> is_occupied(state, 2), states)
                    _, _, cvs, _ = monte_carlo_sampling(
                        MCNewSample(), two, field, params; kb=1.0)
                    @test 0 < high < 200
                    @test only(cvs) ≈ high * (200 - high) / (200 * 199)
                end
            end

            for model in (flat, calc), eq in (0, 2)
                temperatures = [300.0, 310.0, 320.0, 330.0]
                ladder = MetropolisMCParameters(temperatures;
                    equilibrium_steps=eq, sampling_steps=2, random_seed=seed)
                _, snapshots, _, _ = monte_carlo_sampling(MCNewSample(), two, model, ladder)
                current = two
                for (i, temperature) in enumerate(temperatures)
                    start = seed + 2 * (i - 1)
                    if eq > 0
                        _, states, _ = nvt_monte_carlo(MCNewSample(), current, model,
                                                       temperature, eq, start)
                        current = last(states)
                    end
                    _, states, _ = nvt_monte_carlo(MCNewSample(), current, model,
                                                   temperature, 2, start + 1)
                    current = last(states)
                    @test snapshots[i].components == current.components
                end
            end
        end

        # With no equilibration, the production run should use seed + 1 and the supplied kb.
        classical_zero_eq = MetropolisMCParameters([300.0];
            equilibrium_steps=0, sampling_steps=16, random_seed=seed)
        classical_e, classical_configs, classical_cv, classical_rates =
            monte_carlo_sampling(
                MCNewSample(), atomic, ham, classical_zero_eq; kb=1.0)
        classical_pr_e, classical_pr_configs, classical_pr_acc =
            nvt_monte_carlo(
                MCNewSample(), atomic, ham, 300.0, Int64(16),
                Int64(seed + 1); kb=1.0)
        # One adsorbate contributes only the on-site energy at every step.
        @test all(==(-0.04), classical_pr_e)
        @test classical_e[1] == -0.04
        @test iszero(classical_cv[1])
        @test classical_rates[1] == classical_pr_acc / 16
        @test classical_configs[1].components ==
              classical_pr_configs[end].components
        one_sample = MetropolisMCParameters([300.0];
            equilibrium_steps=0, sampling_steps=1, random_seed=seed)
        @test_throws ArgumentError monte_carlo_sampling(
            MCNewSample(), atomic, ham, one_sample)
        @test_throws ArgumentError monte_carlo_sampling(
            MCNewSample(), atomic, calc, one_sample)

        # Atomistic driver: same-seed reproducibility end to end
        p1 = MetropolisMCParameters([500.0];
            equilibrium_steps=100, sampling_steps=100, step_size=0.3, random_seed=99)
        p2 = MetropolisMCParameters([500.0];
            equilibrium_steps=100, sampling_steps=100, step_size=0.3, random_seed=99)
        e1, ls1, cv1, r1 = monte_carlo_sampling(MCRandomWalkMaxE(), deepcopy(hardening_at), hardening_lj, p1)
        e2, ls2, cv2, r2 = monte_carlo_sampling(MCRandomWalkMaxE(), deepcopy(hardening_at), hardening_lj, p2)
        @test e1 == e2
        @test cv1 == cv2
        @test r1 == r2
        @test ls1.walkers[1].configuration.position == ls2.walkers[1].configuration.position
    end
end

@testset "Uphill moves in a two-site adsorption model" begin
    lattice = AtomicLattice{1,SquareLattice}(
        lattice_atom="Pd", supercell_dimensions=(2, 1, 1),
        lattice_constant=3.947, periodicity=(true, true, false),
        adsorbate_atoms=["H"], components=[[true, false]],
        num_nearest_neighbors=0, type_of_sites=["ontop"])
    ns = FreeBird.EnergyEval.pydict()
    FreeBird.EnergyEval.pyimport("builtins").exec("""
class TwoSite:
    def get_potential_energy(self, atoms):
        return float(atoms.positions[-1, 0] > 1)
""", ns)
    model = PyMLPotential(FreeBird.AbstractPotentials.ASEcalculator(ns["TwoSite"]()))

    # A 1 eV uphill proposal has acceptance exp(-1000), zero in Float64.
    cold, states, accepted = nvt_monte_carlo(
        MCNewSample(), lattice, model, 0.001, 200, 42; kb=1.0)
    @test all(iszero, cold)
    @test all(s -> s.components[1] == [true, false], states)
    @test accepted < length(cold)

    # At this temperature exp(-1e-20) rounds to one. Check both sites are reached.
    hot, states, accepted = nvt_monte_carlo(
        MCNewSample(), lattice, model, 1e20, 200, 42; kb=1.0)
    @test extrema(hot) == (0.0, 1.0)
    @test accepted == length(hot)
    @test all(e == Float64(s.components[1][2]) for (e, s) in zip(hot, states))
end
