"""
    MetropolisMCParameters <: SamplingParameters

Parameters for the Metropolis Monte Carlo algorithm.

# Fields
- `temperature::Float64`: The temperature of the system.
- `equilibrium_steps::Int64`: The number of steps to equilibrate the system.
- `sampling_steps::Int64`: The number of steps to sample the system.
- `step_size::Float64`: The step size for the random walk (for atomistic systems).
- `step_size_lo::Float64`: The lower bound of the step size.
- `step_size_up::Float64`: The upper bound of the step size.
- `accept_range::Tuple{Float64, Float64}`: The range of acceptance rates for adjusting the step size.
e.g. (0.25, 0.75) means that the step size will decrease if the acceptance rate is below 0.25 and increase if it is above 0.75.
- `random_seed::Int64`: The seed for the random number generator. The `monte_carlo_sampling`
drivers seed the equilibration phase with `random_seed` and the production phase with
`random_seed + 1`, so the two phases never share a random stream. For
`AtomicLattice`, both seeds advance by two after each temperature.
"""
mutable struct MetropolisMCParameters <: SamplingParameters
    temperatures::Vector{Float64}
    equilibrium_steps::Int64
    sampling_steps::Int64
    step_size::Float64
    step_size_lo::Float64
    step_size_up::Float64
    accept_range::Tuple{Float64, Float64}
    random_seed::Int64
    function MetropolisMCParameters(
        temperatures;
        equilibrium_steps::Int64=10_000,
        sampling_steps::Int64=10_000,
        step_size::Float64=0.01,
        step_size_lo::Float64=0.001,
        step_size_up::Float64=1.0,
        accept_range::Tuple{Float64, Float64}=(0.25, 0.75),
        random_seed::Int64=1234
    )
        new(temperatures, equilibrium_steps, sampling_steps, step_size, step_size_lo, step_size_up, accept_range, random_seed)
    end
end

function _validate_atomic_nvt_inputs(temperature::Float64,
                                     num_steps::Int64, kb::Float64)
    isfinite(temperature) && temperature > 0.0 || throw(ArgumentError(
        "temperature must be finite and positive, got $temperature"))
    num_steps >= 0 || throw(ArgumentError(
        "num_steps must be non-negative, got $num_steps"))
    isfinite(kb) && kb > 0.0 || throw(ArgumentError(
        "kb must be finite and positive, got $kb"))
    thermal_energy = kb * temperature
    isfinite(thermal_energy) && thermal_energy > 0.0 &&
        isfinite(1.0 / thermal_energy) || throw(ArgumentError(
            "kb * temperature and its reciprocal must remain finite and " *
            "positive in Float64"))
    return nothing
end

function _validate_atomic_nvt_parameters(parameters::MetropolisMCParameters,
                                         kb::Float64)
    parameters.equilibrium_steps >= 0 || throw(ArgumentError(
        "equilibrium_steps must be non-negative"))
    parameters.sampling_steps >= 2 || throw(ArgumentError(
        "sampling_steps must be at least 2 to estimate an energy variance"))
    isfinite(kb) && kb > 0.0 || throw(ArgumentError(
        "kb must be finite and positive, got $kb"))
    for temperature in parameters.temperatures
        _validate_atomic_nvt_inputs(temperature, 0, kb)
    end
    return nothing
end


"""
    nvt_monte_carlo(
        mc_routine::MCRoutine,
        lattice::AbstractLattice,
        h::ClassicalHamiltonian,
        temperature::Float64,
        num_steps::Int64,
        random_seed::Int64;
        kb::Float64 = 8.617_333_262e-5  # eV K-1
    )

Perform the NVT Monte Carlo algorithm to sample the lattice configurations.

Note: The Boltzmann constant is set to 8.617333262e-5 eV K\$^{-1}\$. Thus, the units of the temperature
should be in Kelvin, and the units of the energy should be in eV (defined in the Hamiltonian).

# Arguments
- `mc_routine::MCNewSample`: The Monte Carlo routine to use. For lattice sampling, use `MCNewSample`.
- `lattice::AbstractLattice`: The initial lattice configuration.
- `h::ClassicalHamiltonian`: The Hamiltonian containing the on-site and nearest-neighbor interaction energies.
- `temperature::Float64`: The temperature of the system.
- `num_steps::Int64`: The number of Monte Carlo steps.
- `random_seed::Int64`: The seed for the random number generator.
- `kb::Float64`: The Boltzmann constant (default is 8.617333262e-5 eV K-1).

# Returns
- `energies::Vector{Float64}`: The energies of the system at each step.
- `configurations::Vector{typeof(lattice)}`: The configurations of the system at each step.
- `accepted_steps::Int64`: The number of accepted steps.
"""
function nvt_monte_carlo(
    mc_routine::MCNewSample,
    lattice::AbstractLattice,
    h::ClassicalHamiltonian,
    temperature::Float64,
    num_steps::Int64,
    random_seed::Int64;
    kb::Float64 = 8.617_333_262e-5  # eV K-1
)
    return _lattice_nvt_monte_carlo(lattice, h, temperature, num_steps, random_seed, kb)
end

"""
    nvt_monte_carlo(MCNewSample(), lattice::AtomicLattice,
                    potential::PyMLPotential, temperature, num_steps,
                    random_seed; kb=8.617333262e-5)

Sample fixed-composition `AtomicLattice` configurations with a Python-backed
energy model. Returned configurations are independent snapshots.
"""
function nvt_monte_carlo(
    ::MCNewSample,
    lattice::AtomicLattice,
    potential::PyMLPotential,
    temperature::Float64,
    num_steps::Int64,
    random_seed::Int64;
    kb::Float64=8.617_333_262e-5,
)
    return _lattice_nvt_monte_carlo(lattice, potential, temperature, num_steps, random_seed, kb)
end

function _lattice_nvt_monte_carlo(lattice, h, temperature, num_steps, random_seed, kb;
                                  save_trajectory=true)
    lattice isa AtomicLattice && _validate_atomic_nvt_inputs(temperature, num_steps, kb)

    # Set the random seed
    Random.seed!(random_seed)

    # No liveset is built on this path, so run the setup checks here
    AbstractLiveSets._warn_uncoupled_shells(lattice, h)
    AbstractLiveSets._check_cluster_sites(h, lattice)
    AbstractLiveSets._check_field_length(h, lattice)

    energies = Vector{Float64}(undef, num_steps)
    configurations = Vector{typeof(lattice)}(undef, save_trajectory ? num_steps : 1)
    accepted_steps = 0

    current_lattice = deepcopy(lattice)
    current_energy = interacting_energy(current_lattice, h).val
    
    for i in 1:num_steps
        
        # Propose a swap in occupation state (only if it maintains constant N)
        proposed_lattice = deepcopy(current_lattice)

        # generate_random_new_lattice_sample!(proposed_lattice)
        lattice_random_walk!(proposed_lattice)

        # Avoid calling the ASE calculator for a null move.
        unchanged = h isa PyMLPotential && proposed_lattice.components == current_lattice.components
        proposed_energy = unchanged ? current_energy : interacting_energy(proposed_lattice, h).val

        # Metropolis-Hastings acceptance criterion
        # kb = 8.617_333_262e-5  # eV K-1

        ΔE = proposed_energy - current_energy
        if ΔE < 0 || rand() < exp(-ΔE / (kb * temperature))
            current_lattice = lattice isa AtomicLattice ? proposed_lattice : deepcopy(proposed_lattice)
            current_energy = proposed_energy
            accepted_steps += 1
        end

        energies[i] = current_energy
        save_trajectory && (configurations[i] = deepcopy(current_lattice))
    end

    save_trajectory || (configurations[1] = current_lattice)
    return energies, configurations, accepted_steps
end

"""
    nvt_monte_carlo(
        mc_routine::MCRoutine,
        walker::AtomWalker,
        pot::AbstractPotential,
        temperature::Float64,
        num_steps::Int64,
        step_size::Float64,
        random_seed::Int64;
        kb::Float64 = 8.617_333_262e-5  # eV K-1
    )

Perform the NVT Monte Carlo algorithm to sample the atom walker configurations.
Note: The Boltzmann constant is set to 8.617333262e-5 eV K\$^{-1}\$. Thus, the units of the temperature
should be in Kelvin, and the units of the energy should be in eV (defined in the Hamiltonian).

# Arguments
- `mc_routine::MCRoutine`: The Monte Carlo routine to use. For atomistic sampling, use `MCRandomWalkMaxE` or `MCMixedMoves`.
- `walker::AtomWalker`: The initial atom walker configuration.
- `pot::AbstractPotential`: The potential energy function for the atoms.
- `temperature::Float64`: The temperature of the system.
- `num_steps::Int64`: The number of Monte Carlo steps.
- `step_size::Float64`: The step size for the random walk.
- `random_seed::Int64`: The seed for the random number generator.
- `kb::Float64`: The Boltzmann constant (default is 8.617333262e-5 eV K-1).

# Returns
- `energies::Vector{typeof(walker.energy)}`: The energies of the system at each step.
- `configurations::Vector{typeof(walker)}`: The configurations of the system at each step.
"""
function nvt_monte_carlo(
    mc_routine::MCRandomWalkMaxE,
    walker::AtomWalker,
    pot::AbstractPotential,
    temperature::Float64,
    num_steps::Int64,
    step_size::Float64,
    random_seed::Int64;
    kb::Float64 = 8.617_333_262e-5  # eV K-1
)
    # Set the random seed
    Random.seed!(random_seed)

    e_unit = unit(walker.energy)
    
    energies = Vector{typeof(walker.energy)}(undef, num_steps)
    configurations = Vector{typeof(walker)}(undef, num_steps)
    accepted_steps = 0

    current_walker = deepcopy(walker)
    current_energy = interacting_energy(current_walker.configuration, pot, current_walker.list_num_par, current_walker.frozen) + current_walker.energy_frozen_part
    current_walker.energy = current_energy

    for i in 1:num_steps
        proposed_walker = deepcopy(current_walker)
        # move the atoms by 1% of the average cell size
        proposed_walker, ΔE = single_atom_random_walk!(proposed_walker, pot, step_size)
        # Calculate the proposed energy
        proposed_energy = current_energy + ΔE
        # Metropolis-Hastings acceptance criterion
        # kb = 8.617_333_262e-5  # eV K-1
        # ΔE = proposed_energy - current_energy
        if ΔE < 0*e_unit || rand() < exp(-ΔE.val / (kb * temperature))
            current_walker.configuration = proposed_walker.configuration
            current_energy = proposed_energy
            # Keep the walker's energy field in sync with the tracked energy,
            # so stored snapshots carry the energy of their own configuration
            current_walker.energy = current_energy
            accepted_steps += 1
        end
        energies[i] = current_energy
        # Store an independent snapshot: storing the mutated walker itself
        # would alias every recorded step to the final configuration
        configurations[i] = deepcopy(current_walker)
    end

    return energies, configurations, accepted_steps
end

function nvt_monte_carlo(
    mc_routine::MCMixedMoves,
    walker::AtomWalker,
    pot::AbstractPotential,
    temperature::Float64,
    num_steps::Int64,
    step_size::Float64,
    random_seed::Int64;
    kb::Float64 = 8.617_333_262e-5  # eV K-1
)
    # Set the random seed
    Random.seed!(random_seed)

    e_unit = unit(walker.energy)
    
    energies = Vector{typeof(walker.energy)}(undef, num_steps)
    configurations = Vector{typeof(walker)}(undef, num_steps)
    accepted_steps = 0

    current_walker = deepcopy(walker)
    current_energy = interacting_energy(current_walker.configuration, pot, current_walker.list_num_par, current_walker.frozen) + current_walker.energy_frozen_part
    current_walker.energy = current_energy

    for i in 1:num_steps
        freq = [mc_routine.walks_freq, mc_routine.swaps_freq]
        swap_prob = freq[2] / sum(freq)
        proposed_walker = deepcopy(current_walker)
        # Propose a move: one channel draw per step, so every step performs
        # exactly one move type (two independent draws would leave a
        # walks_freq*swaps_freq-weighted channel where neither branch fires and
        # the unchanged configuration is accepted at ΔE = 0 as a null move)
        if rand() > swap_prob
            config = proposed_walker.configuration
            free_index = free_par_index(proposed_walker)
            i_at = rand(free_index)
            # prewalk_energy = interacting_energy(config, pot, proposed_walker.list_num_par, proposed_walker.frozen)
            pos::SVector{3, typeof(0.0u"Å")} = position(config, i_at)
            orig_pos = deepcopy(pos)
            pos = single_atom_random_walk!(pos, step_size)
            pos = periodic_boundary_wrap!(pos, config)
            config.position[i_at] = pos
        else
            #println("Performing a swap move")
            config = proposed_walker.configuration
            free_comp = free_component_index(proposed_walker)
            comp1, comp2 = sample(free_comp, 2, replace=true) # allow swapping within same component
            # (comp1 == comp2) && continue # skip the swap if both components are the same
            ind1 = rand(comp1)
            ind2 = rand(comp2)
            two_atoms_swap!(proposed_walker, ind1, ind2)
        end
        # Calculate the proposed energy
        proposed_energy = interacting_energy(proposed_walker.configuration, pot, proposed_walker.list_num_par, proposed_walker.frozen) + proposed_walker.energy_frozen_part
        proposed_walker.energy = proposed_energy
        # Metropolis-Hastings acceptance criterion
        # kb = 8.617_333_262e-5  # eV K-1
        ΔE = proposed_energy - current_energy
        if ΔE < 0*e_unit || rand() < exp(-ΔE.val / (kb * temperature))
            current_walker = proposed_walker
            current_energy = proposed_energy
            accepted_steps += 1
        end
        energies[i] = current_energy
        # Store an independent snapshot: consecutive rejections would otherwise
        # alias repeated entries to one mutable walker
        configurations[i] = deepcopy(current_walker)
        # println(configurations[i])
    end

    # println(configurations)

    return energies, configurations, accepted_steps
end

"""
    monte_carlo_sampling(
        mc_routine::MCRoutine,
        lattice::AbstractLattice,
        h::ClassicalHamiltonian,
        mc_params::MetropolisMCParameters;
        kb::Float64 = 8.617333262e-5 # eV/K
    )

Perform the Metropolis Monte Carlo sampling algorithm for a range of temperatures.

Note: The Boltzmann constant is set to 8.617333262e-5 eV K\$^{-1}\$. Thus, the units of the temperature
should be in Kelvin, and the units of the energy should be in eV (defined in the Hamiltonian).

# Arguments
- `mc_routine::MCRoutine`: The Monte Carlo routine to use. For lattice sampling, use `MCNewSample`.
- `lattice::AbstractLattice`: The initial lattice configuration.
- `h::ClassicalHamiltonian`: The Hamiltonian containing the on-site and nearest-neighbor interaction energies.
- `mc_params::MetropolisMCParameters`: The parameters for the Metropolis Monte Carlo algorithm.
- `kb::Float64`: The Boltzmann constant in eV/K (default is 8.617333262e-5 eV/K).
  For an `AtomicLattice` with another energy unit, give `kb` in that unit per
  kelvin. A custom `nvt_monte_carlo` method must accept the `kb` keyword to
  use a different value.

# Returns
- `energies::Vector{Float64}`: The energies of the system at each temperature.
- `configs::Vector{typeof(lattice)}`: The configurations of the system at each temperature.
- `cvs::Vector{Float64}`: The heat capacities of the system at each temperature.
- `acceptance_rates::Vector{Float64}`: The acceptance rates of the system at each temperature.
"""
function monte_carlo_sampling(
    mc_routine::MCRoutine,
    lattice::AbstractLattice,
    h::ClassicalHamiltonian,
    mc_params::MetropolisMCParameters;
    kb::Float64 = 8.617333262e-5 # eV/K
)
    if lattice isa AtomicLattice && mc_routine isa MCNewSample
        return _atomic_monte_carlo_sampling(mc_routine, lattice, h, mc_params; kb=kb)
    end

    energies = Vector{Float64}(undef, length(mc_params.temperatures))
    cvs = Vector{Float64}(undef, length(mc_params.temperatures))
    acceptance_rates = Vector{Float64}(undef, length(mc_params.temperatures))
    configs = Vector{typeof(lattice)}(undef, length(mc_params.temperatures))

    # kb = 8.617333262e-5 # eV/K

    for (i, temp) in enumerate(mc_params.temperatures)

        # Equilibrate the lattice
        equilibration_energies, equilibration_configurations, equilibration_accepted_steps = nvt_monte_carlo(
            mc_routine,
            lattice,
            h,
            temp,
            mc_params.equilibrium_steps,
            mc_params.random_seed
        )

        equi_var = var(equilibration_energies)
        equi_mean = mean(equilibration_energies)

        equi_rate = equilibration_accepted_steps / mc_params.equilibrium_steps

        @info "Temperature: $temp K, Equilibration energy: $equi_mean, Variance: $(round(equi_var; sigdigits=4)), Acceptance rate: $(round(equi_rate; sigdigits=4))"


        # Sample the lattice. The production seed is derived from the
        # equilibration seed (random_seed + 1): passing the same seed replays
        # the equilibration random stream, correlating the two phases
        sampling_energies, sampling_configurations, sampling_accepted_steps = nvt_monte_carlo(
            mc_routine,
            equilibration_configurations[end],
            h,
            temp,
            mc_params.sampling_steps,
            mc_params.random_seed + 1
        )

        # Compute the heat capacity
        E = mean(sampling_energies)
        E_var = var(sampling_energies)
        Cv = E_var / (kb * temp^2)

        # Compute the acceptance rate
        acceptance_rate = sampling_accepted_steps / mc_params.sampling_steps

        # Append the results to the DataFrame
        energies[i] = E
        cvs[i] = Cv
        acceptance_rates[i] = acceptance_rate

        configs[i] = sampling_configurations[end]
        lattice = sampling_configurations[end]

        @info "Temperature: $temp K, Energy: $E, Variance: $(round(E_var; sigdigits=4)), Cv: $(round(Cv; sigdigits=4)), Acceptance rate: $(round(acceptance_rate; sigdigits=4))"
    end

    return energies, configs, cvs, acceptance_rates
end

# Shared driver for AtomicLattice energy models.
function _atomic_monte_carlo_sampling(
    routine::MCNewSample,
    lattice::AtomicLattice,
    potential,
    parameters::MetropolisMCParameters;
    kb::Float64=8.617333262e-5,
)
    _validate_atomic_nvt_parameters(parameters, kb)

    # The temperature loop needs every energy but only the final configuration.
    base = potential isa SiteFieldLatticeHamiltonian ? potential.base : potential
    function run_phase(start, temperature, steps, seed)
        if base isa Union{GenericLatticeHamiltonian,MLatticeHamiltonian,
                          ClusterLatticeHamiltonian,PyMLPotential}
            return _lattice_nvt_monte_carlo(start, potential, temperature, steps, seed, kb;
                                            save_trajectory=false)
        end
        # The generic method accepts kb even when a more specific override does not.
        args = (routine, start, potential, temperature, steps, seed)
        if isempty(Base.kwarg_decl(which(nvt_monte_carlo, typeof(args)))) ||
           !hasmethod(nvt_monte_carlo, typeof(args), (:kb,))
            kb == 8.617333262e-5 || throw(ArgumentError(
                "a custom kb requires an nvt_monte_carlo method that accepts kb"))
            return nvt_monte_carlo(args...)
        end
        return nvt_monte_carlo(args...; kb=kb)
    end

    energies = Vector{Float64}(undef, length(parameters.temperatures))
    cvs = similar(energies)
    acceptance_rates = similar(energies)
    configurations = Vector{typeof(lattice)}(undef, length(parameters.temperatures))
    current_lattice = lattice

    for (i, temperature) in enumerate(parameters.temperatures)
        # The final configuration carries over, so each temperature needs fresh draws.
        seed = parameters.random_seed + 2 * (i - 1)
        production_start = if parameters.equilibrium_steps == 0
            current_lattice
        else
            equilibration_energies, equilibration_configurations,
                equilibration_accepted = run_phase(
                    current_lattice, temperature, parameters.equilibrium_steps, seed)
            @info "Temperature: $temperature K, Equilibration energy: $(mean(equilibration_energies)), Variance: $(round(var(equilibration_energies); sigdigits=4)), Acceptance rate: $(round(equilibration_accepted / parameters.equilibrium_steps; sigdigits=4))"
            equilibration_configurations[end]
        end

        sampled_energies, sampled_configurations, sampled_accepted =
            run_phase(production_start, temperature, parameters.sampling_steps, seed + 1)
        # Summing identical floats can round their mean away from the common value.
        mean_energy = allequal(sampled_energies) ? first(sampled_energies) : mean(sampled_energies)
        if !isfinite(mean_energy)
            # The sum of finite samples can overflow even when their mean is finite.
            mean_energy = sum(e -> e / parameters.sampling_steps, sampled_energies)
        end
        # Shift before taking the variance to resolve small gaps on top of
        # a large slab energy. Scale before squaring to avoid overflow.
        scale = temperature * sqrt(kb)
        reference = first(sampled_energies)
        acceptance_rate = sampled_accepted / parameters.sampling_steps
        energies[i] = mean_energy
        cvs[i] = var((e - reference) / scale for e in sampled_energies)
        acceptance_rates[i] = acceptance_rate
        configurations[i] = sampled_configurations[end]
        current_lattice = sampled_configurations[end]
        @info "Temperature: $temperature K, Energy: $mean_energy, Cv: $(round(cvs[i]; sigdigits=4)), Acceptance rate: $(round(acceptance_rate; sigdigits=4))"
    end

    return energies, configurations, cvs, acceptance_rates
end

"""
    monte_carlo_sampling(MCNewSample(), lattice::AtomicLattice,
                         potential::PyMLPotential, parameters; kb=...)

Run fixed-composition Metropolis sampling for an `AtomicLattice` over the
temperature ladder in `parameters`. Temperature `i` uses seeds
`random_seed + 2(i - 1)` for equilibration and `random_seed + 2(i - 1) + 1`
for production, even when equilibration is skipped.
"""
function monte_carlo_sampling(
    routine::MCNewSample,
    lattice::AtomicLattice,
    potential::PyMLPotential,
    parameters::MetropolisMCParameters;
    kb::Float64=8.617333262e-5,
)
    return _atomic_monte_carlo_sampling(
        routine, lattice, potential, parameters; kb=kb)
end

"""
    monte_carlo_sampling(
        mc_routine::MCRoutine,
        at::AtomWalker,
        pot::AbstractPotential,
        mc_params::MetropolisMCParameters;
        kb::Float64 = 8.617333262e-5 # eV/K
    )

Perform the Metropolis Monte Carlo sampling algorithm for a range of temperatures.

Note: The Boltzmann constant is set to 8.617333262e-5 eV K\$^{-1}\$. Thus, the units of the temperature
should be in Kelvin, and the units of the energy should be in eV.

# Arguments
- `mc_routine::MCRoutine`: The Monte Carlo routine to use. For atomistic sampling, use `MCRandomWalkMaxE` or `MCMixedMoves`.
- `at::AtomWalker`: The initial atom walker configuration.
- `pot::AbstractPotential`: The potential energy function.
- `mc_params::MetropolisMCParameters`: The parameters for the Metropolis Monte Carlo algorithm.

# Returns
- `energies::Vector{Float64}`: The energies of the system at each temperature.
- `configs::Vector{typeof(at)}`: The configurations of the system at each temperature.
- `cvs::Vector{Float64}`: The heat capacities of the system at each temperature.
- `acceptance_rates::Vector{Float64}`: The acceptance rates of the system at each temperature.
"""
function monte_carlo_sampling(
    mc_routine::MCRoutine,
    at::AtomWalker,
    pot::AbstractPotential,
    mc_params::MetropolisMCParameters;
    kb::Float64 = 8.617333262e-5 # eV/K
)
    energies = Vector{Float64}(undef, length(mc_params.temperatures))
    cvs = Vector{Float64}(undef, length(mc_params.temperatures))
    acceptance_rates = Vector{Float64}(undef, length(mc_params.temperatures))
    configs = Vector{typeof(at)}(undef, length(mc_params.temperatures))

    # kb = 8.617333262e-5 # eV/K

    for (i, temp) in enumerate(mc_params.temperatures)

        # Equilibrate the lattice
        equilibration_energies, equilibration_configurations, equilibration_accepted_steps = nvt_monte_carlo(
            mc_routine,
            at,
            pot,
            temp,
            mc_params.equilibrium_steps,
            mc_params.step_size,
            mc_params.random_seed
        )

        equi_var = var(equilibration_energies)
        equi_mean = mean(equilibration_energies)

        equi_rate = equilibration_accepted_steps / mc_params.equilibrium_steps

        adjust_step_size(mc_params, equi_rate; range=mc_params.accept_range)

        @info "Temperature: $temp K, Equilibration energy: $equi_mean, Variance: $(round(equi_var.val; sigdigits=4)), Acceptance rate: $(round(equi_rate; sigdigits=4)), Step size: $(round(mc_params.step_size; sigdigits=4))"

        # Sample the walker. The production seed is derived from the
        # equilibration seed (random_seed + 1): passing the same seed replays
        # the equilibration random stream, correlating the two phases
        sampling_energies, sampling_configurations, sampling_accepted_steps = nvt_monte_carlo(
            mc_routine,
            equilibration_configurations[end],
            pot,
            temp,
            mc_params.sampling_steps,
            mc_params.step_size,
            mc_params.random_seed + 1
        )

        # Compute the heat capacity
        E = mean(sampling_energies)
        E_var = var(sampling_energies)
        Cv = E_var / (kb * temp^2)

        # Compute the acceptance rate
        acceptance_rate = sampling_accepted_steps / mc_params.sampling_steps
        adjust_step_size(mc_params, acceptance_rate; range=mc_params.accept_range)

        # Append the results to the DataFrame
        energies[i] = E.val
        cvs[i] = Cv.val
        acceptance_rates[i] = acceptance_rate

        configs[i] = sampling_configurations[end]
        at = sampling_configurations[end]

        @info "Temperature: $temp K, Energy: $E, Variance: $(round(E_var.val; sigdigits=4)), Cv: $(round(Cv.val; sigdigits=4)), Acceptance rate: $(round(acceptance_rate; sigdigits=4)), Step size: $(round(mc_params.step_size; sigdigits=4))"
    end

    ls = AtomWalkers(configs, pot; assign_energy=true)

    return energies, ls, cvs, acceptance_rates
end

# Catch-all for common mistake of omitting MCRoutine as the first argument
function monte_carlo_sampling(system, potential_or_hamiltonian, mc_params::MetropolisMCParameters; kwargs...)
    throw(ArgumentError(
        "`monte_carlo_sampling` requires an `MCRoutine` as the first argument.\n" *
        "For atomistic systems, use e.g. `MCRandomWalkMaxE()` or `MCMixedMoves()`.\n" *
        "For lattice systems, use `MCNewSample()`.\n" *
        "Example: monte_carlo_sampling(MCRandomWalkMaxE(), walker, potential, params)"
    ))
end
