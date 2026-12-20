"""
    WangLandauParameters

A structure to hold the parameters for the Wang-Landau sampling scheme.

# Fields
- `num_steps::Int64`: The number of Monte Carlo steps.
- `flatness_criterion::Float64`: The criterion for flatness of the histogram.
- `f_initial::Float64`: The initial modification factor.
- `f_min::Float64`: The minimum modification factor.
- `energy_bins::Vector{Float64}`: The pre-supplied energy bins.
- `max_iter::Int64`: The maximum number of iterations in each flatness check.
- `step_size::Float64`: The step size for the random walk (for atomistic systems).
- `random_seed::Int64`: The seed for the random number generator.
"""
mutable struct WangLandauParameters <: SamplingParameters
    num_steps::Int64
    flatness_criterion::Float64
    f_initial::Float64
    f_min::Float64
    energy_bins::Vector{Float64}
    max_iter::Int64
    step_size::Float64
    random_seed::Int64
end

"""
    WangLandauParameters(; 
        num_steps::Int64=100,
        flatness_criterion::Float64=0.8,
        f_initial::Float64=Float64(MathConstants.e),
        f_min::Float64=exp(1e-8),
        energy_min::Float64=0.0,
        energy_max::Float64=1.0,
        num_energy_bins::Int64=100,
        max_iter::Int64=1000,
        step_size::Float64=0.01,
        random_seed::Int64=1234
    )

Create a `WangLandauParameters` object with the specified parameters.

# Arguments
- `num_steps::Int64`: The number of Monte Carlo steps.
- `flatness_criterion::Float64`: The criterion for flatness of the histogram.
- `f_initial::Float64`: The initial modification factor.
- `f_min::Float64`: The minimum modification factor.
- `energy_min::Float64`: The minimum energy.
- `energy_max::Float64`: The maximum energy.
- `num_energy_bins::Int64`: The number of energy bins.
- `max_iter::Int64`: The maximum number of iterations in each flatness check.
- `random_seed::Int64`: The seed for the random number generator.

# Returns
- `WangLandauParameters`: The parameters for the Wang-Landau sampling scheme.
"""
function WangLandauParameters(;
            num_steps::Int64=100,
            flatness_criterion::Float64=0.8,
            f_initial::Float64=Float64(MathConstants.e),
            f_min::Float64=exp(1e-8),
            energy_min::Float64=0.0,
            energy_max::Float64=1.0,
            num_energy_bins::Int64=100,
            max_iter::Int64=1000,
            step_size::Float64=0.01,
            random_seed::Int64=1234,
            )
    energy_bins = collect(range(energy_min, stop=energy_max, length=num_energy_bins))
    WangLandauParameters(num_steps, flatness_criterion, f_initial, f_min, energy_bins, max_iter, step_size, random_seed)
end


# Function to determine the bin index for a given energy
function get_bin_index(energy::Float64, bins::Vector{Float64})
    return searchsortedfirst(bins, energy) - 1 # if hits the bin edge, it will be assigned to the previous bin
end

@inline _lattice_bin_index(::AbstractLattice, energy, bins) = get_bin_index(energy, bins)

# The sampler checks the energy window before lookup. Each entropy entry
# corresponds to the energy at the same index in cv.
function _lattice_bin_index(::AtomicLattice, energy, bins)
    upper = searchsortedfirst(bins, energy; lt=(<))
    upper == 1 && return 1
    lower = upper - 1
    return energy - bins[lower] <= bins[upper] - energy ? lower : upper
end

function _validate_atomic_wl_parameters(parameters::WangLandauParameters)
    parameters.num_steps > 0 || throw(ArgumentError("num_steps must be positive"))
    parameters.max_iter >= 0 || throw(ArgumentError("max_iter must be non-negative"))
    isfinite(parameters.flatness_criterion) &&
        0.0 <= parameters.flatness_criterion < 1.0 || throw(ArgumentError(
            "flatness_criterion must be finite and satisfy 0 ≤ criterion < 1"))
    1.0 < parameters.f_min < parameters.f_initial < Inf ||
        throw(ArgumentError("Wang-Landau factors must satisfy 1 < f_min < f_initial < Inf"))
    bins = parameters.energy_bins
    length(bins) >= 2 && all(isfinite, bins) &&
        all(i -> bins[i] < bins[i + 1], 1:(length(bins) - 1)) ||
        throw(ArgumentError("energy_bins must contain at least two finite, " *
                            "strictly increasing values"))
    return nothing
end


"""
    wang_landau(
        lattice::AbstractLattice,
        h,
        wl_params::WangLandauParameters
    )

    wang_landau(
        walker::AtomWalker,
        pot::AbstractPotential,
        wl_params::WangLandauParameters
    )

Perform the Wang-Landau sampling scheme for a lattice or an atomistic system.

# Arguments
- `lattice::AbstractLattice`/`walker::AtomWalker`: The initial lattice/atomistic configuration.
- `h`/`pot::AbstractPotential`: The energy model for the lattice/atomistic
  system. An `AtomicLattice` accepts either a `ClassicalHamiltonian` or a
  `PyMLPotential`.
- `wl_params::WangLandauParameters`: The parameters for the Wang-Landau sampling scheme.
  For `AtomicLattice`, choose finite factors with `1 < f_min < f_initial` and
  representative energies covering the accessible range. Each energy maps
  to the closest grid value, with ties going to the lower value.

# Returns
- `df::DataFrame`/`energies::Vector{Float64}`: The energies of the system at each step.
- `configs::Vector{AbstractLattice}`/`configs::Vector{AtomWalker}`: The configurations of the system at each step.
- `wl_params::WangLandauParameters`: The parameters for the Wang-Landau sampling scheme.
- `S::Vector{Float64}`: The entropy of the system.
- `H::Vector{Int64}`: The histogram of the system.
"""
wang_landau(lattice::AbstractLattice, h::ClassicalHamiltonian, params::WangLandauParameters) =
    _lattice_wang_landau(lattice, h, params)

wang_landau(lattice::AtomicLattice, potential::PyMLPotential, params::WangLandauParameters) =
    _lattice_wang_landau(lattice, potential, params)

function _lattice_wang_landau(lattice, h, wl_params)
    lattice isa AtomicLattice && _validate_atomic_wl_parameters(wl_params)
    # Set the random seed
    Random.seed!(wl_params.random_seed)

    # No liveset is built on this path, so run the setup checks here
    AbstractLiveSets._warn_uncoupled_shells(lattice, h)
    AbstractLiveSets._check_cluster_sites(h, lattice)
    AbstractLiveSets._check_field_length(h, lattice)

    energy_bins_count = length(wl_params.energy_bins)
    
    # Set g(E) = 1 and H(E) = 0
    # g = ones(Float64, energy_bins_count)
    S = zeros(Float64, energy_bins_count)  # Entropy
    H = zeros(Int64, energy_bins_count)

    energies = Float64[]
    configs = AbstractLattice[]
    
    # Choose a modification factor
    f = wl_params.f_initial
    
    current_lattice = deepcopy(lattice)
    current_energy = interacting_energy(current_lattice, h).val
    if lattice isa AtomicLattice
        isfinite(current_energy) || throw(DomainError(current_energy,
            "the initial AtomicLattice energy must be finite"))
        first(wl_params.energy_bins) <= current_energy <= last(wl_params.energy_bins) ||
            throw(ArgumentError("the initial AtomicLattice energy must lie " *
                                "within energy_bins"))
    end
    
    # push!(energies, current_energy)
    # push!(configurations, deepcopy(current_lattice))
    push!(energies, current_energy)
    push!(configs, deepcopy(current_lattice))
    counter = 0

    while f > wl_params.f_min

        counter += 1
        accepted = 0

        for _ in 1:wl_params.num_steps        
            # Propose a swap in occupation state (only if it maintains constant N)
            proposed_lattice = deepcopy(current_lattice)

            # generate_random_new_lattice_sample!(proposed_lattice)
            lattice_random_walk!(proposed_lattice)

            # A null swap still contributes to the histogram.
            unchanged = h isa PyMLPotential && proposed_lattice.components == current_lattice.components
            proposed_energy = unchanged ? current_energy : interacting_energy(proposed_lattice, h).val
            lattice isa AtomicLattice && !isfinite(proposed_energy) &&
                throw(DomainError(proposed_energy,
                    "the proposed AtomicLattice energy must be finite"))

            if proposed_energy > wl_params.energy_bins[end] || proposed_energy < wl_params.energy_bins[1]
                continue
            end
            
            current_bin = _lattice_bin_index(lattice, current_energy, wl_params.energy_bins)
            proposed_bin = _lattice_bin_index(lattice, proposed_energy, wl_params.energy_bins)

            # Calculate the ratio of the density of states which results if the occupation state is swapped
            # η = g[current_bin] / g[proposed_bin]
            η = exp(S[current_bin] - S[proposed_bin])

            # Generate a random number r such that 0 < r < 1
            r = rand()

            # If r < η, swap the occupation state
            if r < η
                current_lattice = lattice isa AtomicLattice ? proposed_lattice : deepcopy(proposed_lattice)
                current_energy = proposed_energy
                accepted += 1
            end

            # Set g(E) = g(E) * f and H(E) = H(E) + 1
            current_bin = _lattice_bin_index(lattice, current_energy, wl_params.energy_bins)
            # g[current_bin] *= f
            S[current_bin] += log(f)
            H[current_bin] += 1

        end

        @info "Iteration: $counter, f = $f, current_energy = $current_energy, acceptance rate = $(accepted/wl_params.num_steps)"

        # If the histogram is flat, decrease f, e.g. f_{i + 1} = f_i^{1/2}
        non_zero_histogram = H[H .> 0]
        if length(non_zero_histogram) > 0 && minimum(non_zero_histogram) > wl_params.flatness_criterion * mean(non_zero_histogram)
            f = sqrt(f)
            H .= 0
            # Print progress
            @info "f = $f, iterations = $counter. Saving the current entropy to entropy.csv"
            df = DataFrame(energy=wl_params.energy_bins, entropy=S)
            write_df("entropy.csv", df)
            counter = 0
            push!(configs, deepcopy(current_lattice))
            push!(energies, current_energy)
        elseif counter > wl_params.max_iter
            @warn "Maximum number of iterations reached!"
            break
        end
    end

    return energies, configs, wl_params, S, H
end


function wang_landau(
    walker::AtomWalker,
    pot::AbstractPotential,
    wl_params::WangLandauParameters
    )

    # Set the random seed
    Random.seed!(wl_params.random_seed)

    # e_unit = unit(walker.energy)
    # cell_vec = walker.configuration.cell.cell_vectors
    # cell_volume = cell_vec[1][1] * cell_vec[2][2] * cell_vec[3][3]
    # cell_size = cbrt(cell_volume).val
    
    energy_bins_count = length(wl_params.energy_bins)
    
    # Set g(E) = 1 and H(E) = 0
    # g = ones(Float64, energy_bins_count)
    S = zeros(Float64, energy_bins_count)  # Entropy
    H = zeros(Int64, energy_bins_count)

    df = DataFrame(energy=wl_params.energy_bins, entropy=S)

    energies = Float64[]
    configs = AtomWalker[]
    
    # Choose a modification factor
    f = wl_params.f_initial

    current_walker = deepcopy(walker)
    current_energy = interacting_energy(current_walker.configuration, pot, current_walker.list_num_par, current_walker.frozen) + current_walker.energy_frozen_part
    current_walker.energy = current_energy
    println("Initial energy: ", current_energy)
    push!(energies, current_energy.val)
    push!(configs, deepcopy(current_walker))
    counter = 0

    while f > wl_params.f_min

        counter += 1

        accepted = 0

        for _ in 1:wl_params.num_steps
            
            # Propose a swap in occupation state (only if it maintains constant N)
            proposed_walker = deepcopy(current_walker)

            proposed_walker, ΔE = single_atom_random_walk!(proposed_walker, pot, wl_params.step_size)

            # Calculate the proposed energy
            # proposed_energy = interacting_energy(proposed_walker.configuration, pot, proposed_walker.list_num_par, proposed_walker.frozen) + proposed_walker.energy_frozen_part
            # proposed_walker.energy = proposed_energy
            proposed_energy = current_energy + ΔE
            proposed_walker.energy = proposed_energy
            # @info "Proposed energy: $proposed_energy"

            if proposed_energy.val > wl_params.energy_bins[end] || proposed_energy.val < wl_params.energy_bins[1]
                continue
            end
            
            
            current_bin = get_bin_index(current_energy.val, wl_params.energy_bins)
            proposed_bin = get_bin_index(proposed_energy.val, wl_params.energy_bins)

            # if current_bin == proposed_bin
            #     continue
            # end

            # Calculate the ratio of the density of states which results if the occupation state is swapped
            # η = g[current_bin] / g[proposed_bin]
            η = exp(S[current_bin] - S[proposed_bin])

            # Generate a random number r such that 0 < r < 1
            r = rand()

            # If r < η, swap the occupation state
            if r < η
                current_walker = deepcopy(proposed_walker)
                current_energy = proposed_energy
                accepted += 1
                # push!(configs, current_walker)
                # @info "Accepted, energy = $current_energy"
            end

            # Set g(E) = g(E) * f and H(E) = H(E) + 1
            current_bin = get_bin_index(current_energy.val, wl_params.energy_bins)
            # g[current_bin] *= f
            S[current_bin] += log(f)
            H[current_bin] += 1

            push!(energies, current_energy.val)
        end

        @info "Iteration: $counter, f = $f, current_energy = $current_energy, acceptance rate = $(accepted/wl_params.num_steps)"
        
        # Save the last configuration
        push!(configs, deepcopy(current_walker)) 

        # If the histogram is flat, decrease f, e.g. f_{i + 1} = f_i^{1/2}
        non_zero_histogram = H[H .> 0]
        if length(non_zero_histogram) > 0 && minimum(non_zero_histogram) > wl_params.flatness_criterion * mean(non_zero_histogram)
            f = sqrt(f)
            # Print progress
            @info "Update f = $f, iterations = $counter"
            H .= 0
            counter = 0
            @info "Saving the current entropy to entropy.csv"
            df = DataFrame(energy=wl_params.energy_bins, entropy=S)
            write_df("entropy.csv", df)
        elseif counter > wl_params.max_iter
            @warn "Maximum number of iterations reached!"
            break
        end
    end

    return energies, configs, wl_params, S, H
end
