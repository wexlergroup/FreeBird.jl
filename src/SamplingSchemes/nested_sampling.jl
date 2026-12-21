"""
    mutable struct NestedSamplingParameters <: SamplingParameters

The `NestedSamplingParameters` struct represents the parameters used in the nested sampling scheme.

# Fields
- `mc_steps::Int64`: The number of total Monte Carlo moves to perform. For a parallel MC routine, this number will be distributed among workers.
If `mc_steps` is not divisible by the number of workers, the actual number of MC moves per worker will be `ceil(mc_steps / nworkers())`.
- `initial_step_size::Float64`: The initial step size, which is the fallback step size if MC routine fails to accept a move.
- `step_size::Float64`: The on-the-fly step size used in the sampling process.
- `step_size_lo::Float64`: The lower bound of the step size.
- `step_size_up::Float64`: The upper bound of the step size.
- `accept_range::Tuple{Float64, Float64}`: The range of acceptance rates for adjusting the step size.
e.g. (0.25, 0.75) means that the step size will decrease if the acceptance rate is below 0.25 and increase if it is above 0.75.
- `fail_count::Int64`: Consecutive steps whose walk accepted no move (their unmoved clones
are kept when below the ceiling).
- `allowed_fail_count::Int64`: The maximum number of failed MC moves allowed before resetting the step size.
- `energy_perturbation::Float64`: The perturbation value used to adjust the energy of the walkers.
- `random_seed::Int64`: The seed for the random number generator.
- `cluster_p::Float64`: Current cluster growth probability for geometric cluster moves (mutable runtime state).
- `cluster_accepted::Float64`: Accepted cluster moves in the current adjustment window.
- `cluster_total::Float64`: Total cluster moves attempted in the current adjustment window.
- `cluster_p_history::Vector{Float64}`: Trajectory of cluster_p values after each adaptive adjustment.
- `cluster_accept_history::Vector{Float64}`: Acceptance rate at each adaptive adjustment.
- `cluster_adjust_iterations::Vector{Int}`: NS iteration index at each adaptive adjustment.
- `plateau_refill_target::Int64`: Internal bookkeeping for plateau-aware culling in the
  serial atomistic steps: the live-set size to restore once a block of exact energy ties
  has been fully evicted without replacement. `0` (the default) means no plateau block is
  in progress; the field is set and cleared by `nested_sampling_step!` and should not be
  set by callers.
- `plateau_copy_block::Bool`: Internal bookkeeping beside `plateau_refill_target`: whether
  the block in progress was classified, when its first walker was evicted, as copies of
  one configuration (see `_copy_tie_block`). Set and cleared with the target.
- `compression::Symbol`: The compression convention the serial atomistic step methods
  charge for an ordinary cull from `n_live` walkers into the `log_compression` ledger
  column: `:geometric` (the default) charges `-1/n_live`, the mean of `ln t` for the
  shrinkage factor `t ~ Beta(n_live, 1)` (Skilling's convention); `:mean` charges
  `log(n_live/(n_live + 1))`, the log of the mean of `t`, which reproduces ledgers written
  before this field existed bit for bit. Plateau-tie evictions charge
  `log((n_live - 1)/n_live)` under both, since that factor is a volume-fraction estimate
  rather than a moment of a shrinkage variate; the evictions of a block of copies of one
  configuration are charged as ordinary culls at the block's starting live count
  (see `_copy_tie_block`). The choice never enters a walk or an
  acceptance decision: it changes the recorded column and nothing else. See `ωᵢ` in
  `AnalysisTools` for the reduction-side keyword of the same name and the size of the
  difference between the conventions.
"""
mutable struct NestedSamplingParameters <: SamplingParameters
    mc_steps::Int64
    initial_step_size::Float64
    step_size::Float64
    step_size_lo::Float64
    step_size_up::Float64
    accept_range::Tuple{Float64, Float64}
    fail_count::Int64
    allowed_fail_count::Int64
    energy_perturbation::Float64
    random_seed::Int64
    cluster_p::Float64
    cluster_accepted::Float64
    cluster_total::Float64
    cluster_p_history::Vector{Float64}
    cluster_accept_history::Vector{Float64}
    cluster_adjust_iterations::Vector{Int}
    plateau_refill_target::Int64
    move_stats::Dict{Symbol,Int}
    compression::Symbol
    plateau_copy_block::Bool
end

# the full positional form without the block classification (a block starts unclassified)
NestedSamplingParameters(args::Vararg{Any,19}) = NestedSamplingParameters(args..., false)

function NestedSamplingParameters(;
            mc_steps::Int64=200,
            initial_step_size::Float64=0.01,
            step_size::Float64=0.1,
            step_size_lo::Float64=1e-6,
            step_size_up::Float64=1.0,
            accept_range::Tuple{Float64, Float64}=(0.25, 0.75),
            fail_count::Int64=0,
            allowed_fail_count::Int64=100,
            energy_perturbation::Float64=1e-12,
            random_seed::Int64=1234,
            cluster_p::Float64=0.3,
            cluster_accepted::Float64=0.0,
            cluster_total::Float64=0.0,
            cluster_p_history::Vector{Float64}=Float64[],
            cluster_accept_history::Vector{Float64}=Float64[],
            cluster_adjust_iterations::Vector{Int}=Int[],
            plateau_refill_target::Int64=0,
            move_stats::Dict{Symbol,Int}=Dict{Symbol,Int}(),
            compression::Symbol=:geometric,
            )
    _check_compression(compression)
    NestedSamplingParameters(mc_steps, initial_step_size, step_size, step_size_lo, step_size_up, accept_range, fail_count, allowed_fail_count, energy_perturbation, random_seed, cluster_p, cluster_accepted, cluster_total, cluster_p_history, cluster_accept_history, cluster_adjust_iterations, plateau_refill_target, move_stats, compression, false)
end

"""
    LatticeNestedSamplingParameters(;
            mc_steps::Int64=100,
            energy_perturbation::Float64=1e-12,
            fail_count::Int64=0,
            allowed_fail_count::Int64=10,
            random_seed::Int64=1234,
            cluster_p::Float64=0.3,
            )
A convenience constructor for `NestedSamplingParameters` with default values suitable for lattice systems.
"""
function LatticeNestedSamplingParameters(;
            mc_steps::Int64=100,
            energy_perturbation::Float64=1e-12,
            fail_count::Int64=0,
            allowed_fail_count::Int64=10,
            random_seed::Int64=1234,
            cluster_p::Float64=0.3,
            )
    NestedSamplingParameters(mc_steps=mc_steps, fail_count=fail_count, allowed_fail_count=allowed_fail_count, energy_perturbation=energy_perturbation, random_seed=random_seed, cluster_p=cluster_p)
end


"""
    abstract type MCRoutine

An abstract type representing a Monte Carlo routine.

Currently, the following concrete types are supported:
- `MCRandomWalkMaxE`: A type for generating a new walker by performing a random walk for decorrelation on the
highest-energy walker.
- `MCRandomWalkClone`: A type for generating a new walker by cloning an existing walker and performing a random walk
for decorrelation.
- `MCNewSample`: A type for generating a new walker from a random configuration. Currently, it is intended to use 
this routine for lattice gas systems.
- `MCMixedMoves`: A type for generating a new walker by performing random walks and swapping atoms. Currently, it is
intended to use this routine for multi-component systems. The actual number of random walks and swaps to perform is
determined by the weights of the fields `walks_freq` and `swaps_freq`. See [`MCMixedMoves`](@ref).
- `MCRejectionSampling`: A type for generating a new walker by performing rejection sampling. Currently, it is intended
to use this routine for lattice gas systems.
- `MCDistributed`: A type for generating new walkers by performing random walks for decorrelation in parallel using Distributed.jl.
This routine supports multiple culling walkers and multiple decorrelation walkers. See [`MCDistributed`](@ref).
"""
abstract type MCRoutine end

"""
    abstract type MCRoutineParallel <: MCRoutine
(Internal) An abstract type representing a parallel Monte Carlo routine.
"""
abstract type MCRoutineParallel <: MCRoutine end

"""
    struct MCRandomWalkMaxE <: MCRoutine
A type for generating a new walker by performing a random walk for decorrelation on the highest-energy walker.
"""
struct MCRandomWalkMaxE <: MCRoutine 
    dims::Vector{Int64}
    function MCRandomWalkMaxE(dims::Vector{Int64}=[1, 2, 3])
        new(dims)
    end
end

"""
    struct MCRandomWalkClone <: MCRoutine
A type for generating a new walker by cloning an existing walker and performing a random walk for decorrelation.
"""
struct MCRandomWalkClone <: MCRoutine 
    dims::Vector{Int64}
    function MCRandomWalkClone(;dims::Vector{Int64}=[1, 2, 3])
        new(dims)
    end
end

"""
    struct MCRandomWalkCloneParallel <: MCRoutineParallel
A type for generating a new walker by cloning an existing walker and performing a random walk for decorrelation in parallel.
"""
struct MCRandomWalkCloneParallel <: MCRoutineParallel
    dims::Vector{Int64}
    function MCRandomWalkCloneParallel(;dims::Vector{Int64}=[1, 2, 3])
        new(dims)
    end
end

"""
    struct MCDistributed <: MCRoutineParallel
A type for generating new walkers by performing random walks for decorrelation in parallel using Distributed.jl.
# Fields
- `n_cull::Int64`: The number of lowest-energy walkers to cull (replace) in each iteration. The default is 1.
- `n_decorr::Int64`: The number of walkers to use for decorrelation (random walks). The default is `nworkers() - 1`.
- `dims::Vector{Int64}`: The dimensions along which to perform the random walks.
"""
struct MCDistributed <: MCRoutineParallel
    n_cull::Int64
    n_decorr::Int64
    dims::Vector{Int64}
    function MCDistributed(;n_cull::Int64=1, n_decorr::Int64=nworkers()-1, dims::Vector{Int64}=[1, 2, 3])
        if n_cull + n_decorr != nworkers()
            error("n_cull + n_decorr must be equal to the number of workers: $(nworkers())")
        end
        @info "Distributed nested sampling initiated: n_cull: $n_cull, n_decorr: $n_decorr, total workers: $(n_cull + n_decorr)"
        new(n_cull, n_decorr, dims)
    end
end

"""
    MCRandomWalkMaxEParallel <: MCRoutineParallel
A type for generating a new walker by performing a random walk for decorrelation on the highest-energy walker(s) in parallel.
"""
struct MCRandomWalkMaxEParallel <: MCRoutineParallel
    dims::Vector{Int64}
    function MCRandomWalkMaxEParallel(;dims::Vector{Int64}=[1, 2, 3])
        new(dims)
    end
end

"""
    struct MCNewSample <: MCRoutine
A type for generating a new walker from a random configuration. Currently, it is intended to use this routine for lattice gas systems.
"""
struct MCNewSample <: MCRoutine end

"""
    struct MCMixedMoves <: MCRoutine
A type for generating a new walker by performing a mix of random walks, atom swaps, and/or geometric cluster moves.
For atomistic systems, the `walks_freq` and `swaps_freq` fields control the ratio of random walks to atom swaps.
For lattice systems, `walks_freq` and `clusters_freq` control the ratio of local swap moves to geometric cluster moves.

# Fields
- `walks_freq::Int`: The frequency of random walks (atomistic) or local swaps (lattice) to perform.
- `swaps_freq::Int`: The frequency of atom swaps to perform (atomistic only).
- `clusters_freq::Int`: The frequency of geometric cluster moves to perform (lattice only, default 0).
- `initial_cluster_p::Float64`: Starting growth probability for cluster moves (default 0.3).
- `target_cluster_accept::Float64`: Target acceptance rate for adaptive cluster p tuning (default 0.3).
- `cluster_adjust_interval::Int`: Number of NS iterations between cluster p adjustments (default 50).
- `cluster_p_floor::Float64`: Lower bound for adaptive cluster p (default 0.01).
- `cluster_p_ceiling::Float64`: Upper bound for adaptive cluster p (default 1.0).
- `incremental::Bool`: Opt-in incremental energy evaluation in the lattice
  local-swap kernel (default `false` = the shipped full-recompute
  arithmetic, draw-count and digit identical). When `true`, the lattice
  mixed step passes it to `MC_random_walk!`, which under a Hamiltonian with
  `supports_site_deltas` advances a per-walk raw-energy anchor by exact
  O(z) `site_flip_delta` sums; cluster proposals (`MC_cluster_walk!`),
  multi-component walkers, and unsupported Hamiltonians keep the full
  recompute. The delta path accumulates energy in a different
  floating-point order, so same-seed trajectories are not digit-identical
  to the default; flipping the default is deliberately out of scope. A
  swap-only incremental walk is
  `MCMixedMoves(walks_freq=1, clusters_freq=0, incremental=true)`.
  Atomistic systems ignore the field.
- `perturbation_mode::Symbol`: How the lattice walks apply the tie-breaking
  perturbation (`energy_perturbation`), passed to `MC_random_walk!` and
  `MC_cluster_walk!`: `:per_proposal` (the default, the shipped stream) or
  `:carried` (opt-in: each walker keeps its own perturbation through a
  proposal and redraws it after every step from its law given its
  arrangement, so moves inside a level of equal energy are not frozen as the
  ceiling descends into it). Under `:carried` a move that leaves the
  arrangement unchanged passes whenever the walker is below the ceiling, so
  the cluster acceptance rate that tunes the cluster growth probability
  counts such moves. Atomistic systems ignore the field.
"""
mutable struct MCMixedMoves <: MCRoutine
    walks_freq::Int
    swaps_freq::Int
    clusters_freq::Int
    initial_cluster_p::Float64
    target_cluster_accept::Float64
    cluster_adjust_interval::Int
    cluster_p_floor::Float64
    cluster_p_ceiling::Float64
    incremental::Bool
    perturbation_mode::Symbol
end

# Eight-positional constructor (the field set before `incremental` was
# appended): keeps every shipped positional call working with the default.
function MCMixedMoves(walks_freq::Int, swaps_freq::Int, clusters_freq::Int,
                      initial_cluster_p::Float64, target_cluster_accept::Float64,
                      cluster_adjust_interval::Int, cluster_p_floor::Float64,
                      cluster_p_ceiling::Float64)
    MCMixedMoves(walks_freq, swaps_freq, clusters_freq,
                 initial_cluster_p, target_cluster_accept, cluster_adjust_interval,
                 cluster_p_floor, cluster_p_ceiling, false)
end

# Nine-positional constructor (the field set before `perturbation_mode` was
# appended): keeps every shipped positional call working with the default.
# Untyped, so that it forwards to the converting field constructor exactly as
# the nine-field default constructor did (an Int where a Float64 field stands,
# for example)
MCMixedMoves(walks_freq, swaps_freq, clusters_freq, initial_cluster_p, target_cluster_accept,
             cluster_adjust_interval, cluster_p_floor, cluster_p_ceiling, incremental) =
    MCMixedMoves(walks_freq, swaps_freq, clusters_freq,
                 initial_cluster_p, target_cluster_accept, cluster_adjust_interval,
                 cluster_p_floor, cluster_p_ceiling, incremental, :per_proposal)

# Backward-compatible constructor: MCMixedMoves(5, 1)
function MCMixedMoves(walks_freq::Int, swaps_freq::Int)
    MCMixedMoves(walks_freq, swaps_freq, 0, 0.3, 0.3, 50, 0.01, 1.0)
end

# Keyword constructor for lattice use
function MCMixedMoves(;
    walks_freq::Int=1,
    swaps_freq::Int=0,
    clusters_freq::Int=1,
    initial_cluster_p::Float64=0.3,
    target_cluster_accept::Float64=0.3,
    cluster_adjust_interval::Int=50,
    cluster_p_floor::Float64=0.01,
    cluster_p_ceiling::Float64=1.0,
    incremental::Bool=false,
    perturbation_mode::Symbol=:per_proposal,
)
    MonteCarloMoves._check_perturbation_mode(perturbation_mode)
    MCMixedMoves(walks_freq, swaps_freq, clusters_freq,
                 initial_cluster_p, target_cluster_accept, cluster_adjust_interval,
                 cluster_p_floor, cluster_p_ceiling, incremental, perturbation_mode)
end

"""
    struct MCMixedMovesParallel <: MCRoutineParallel
A type for generating a new walker by performing random walks and swapping atoms in parallel. Currently, it is intended to use this routine for
multi-component systems. The actual number of random walks and swaps to perform is determined by the weights of the fields `walks_freq` and `swaps_freq`.
For example, if `walks_freq=4` and `swaps_freq=1`, then the probability of performing a random walk is 4/5, and the probability of performing a swap is 1/5.

# Fields
- `walks_freq::Int`: The frequency of random walks to perform.
- `swaps_freq::Int`: The frequency of atom swaps to perform.
"""
mutable struct MCMixedMovesParallel <: MCRoutineParallel
    walks_freq::Int
    swaps_freq::Int
end

"""
    struct MCRejectionSampling <: MCRoutine
A type for generating a new walker by performing rejection sampling. Currently, it is intended to use this routine for lattice gas systems.
"""
struct MCRejectionSampling <: MCRoutine end


# ======================================================================
# Grand-canonical nested sampling types
# ======================================================================

"""
    struct MCGrandCanonicalMoves <: MCRoutine

A type for generating a new walker using grand-canonical MCMC moves that mix
fixed-N moves (local swaps and/or geometric cluster moves) with single-site
particle insertion and deletion.

# Fields
- `p_move::Float64`: Probability of a fixed-N move per MCMC step (default 0.5).
- `p_insert::Float64`: Probability of a particle insertion per step (default 0.25).
  The deletion probability is `1 - p_move - p_insert`.
- `clusters_freq::Int`: Relative weight of cluster moves within the fixed-N branch (default 0 = disabled).
- `swaps_freq::Int`: Relative weight of local swaps within the fixed-N branch (default 1).
- `initial_cluster_p::Float64`: Starting growth probability for geometric cluster moves (default 0.3).
- `target_cluster_accept::Float64`: Target acceptance rate for adaptive cluster p tuning (default 0.3).
- `cluster_adjust_interval::Int`: Number of NS iterations between cluster p adjustments (default 50).
- `cluster_p_floor::Float64`: Lower bound for adaptive cluster p (default 0.01).
- `cluster_p_ceiling::Float64`: Upper bound for adaptive cluster p (default 1.0).
- `p_bias::Float64`: Probability an insertion draws from the biased site set
  (default 0.0 = legacy uniform insertions).
- `bias_predicate::Symbol`: Biased-set predicate, `:contact` or `:cavity`
  (default `:contact`).
- `bias_shells::Int`: Neighbor shells scanned by the predicate (default 1).
- `incremental::Bool`: Opt-in incremental energy evaluation in the walk kernel
  (default `false` = the shipped full-recompute arithmetic, draw-count and
  digit identical). When `true`, non-cluster proposals under a Hamiltonian
  with `supports_site_deltas` advance a per-walk raw-energy anchor by exact
  O(z) `site_flip_delta` sums; cluster proposals and unsupported Hamiltonians
  fall back to the full recompute, which also re-anchors the accumulator.
  The delta path accumulates energy in a different floating-point order, so
  same-seed trajectories are not digit-identical to the default; flipping
  the default is deliberately out of scope (a published-run reproducibility
  contract).
- `swap_mode::Symbol`: Local-swap proposal distribution, `:uniform_pair`
  (default; the shipped uniform site-pair draw, in which equal-occupancy
  pairs are accepted no-ops counted by the `swap_null_*` subset counters) or
  `:occupied_empty` (opt-in; `hop_from` uniform over occupied sites and
  `hop_to` uniform over empty sites, symmetric with no acceptance
  correction, zero nulls by construction, guard-skipped on empty and full
  lattices). `:occupied_empty` changes the random stream and stays off by
  default.
- `perturbation_mode::Symbol`: How the walk applies the tie-breaking
  perturbation (`energy_perturbation`): `:per_proposal` (the default, the
  shipped stream) or `:carried` (opt-in: each walker keeps its own
  perturbation through a proposal and redraws it after every step from its
  law given its arrangement; see `MC_grand_canonical_walk!`).

When `clusters_freq == 0` (the default), the fixed-N branch uses only local swaps
(`lattice_random_walk!`), preserving backward compatibility with existing scripts.
When `clusters_freq > 0`, the fixed-N branch mixes geometric cluster moves with
local swaps according to the `clusters_freq:swaps_freq` ratio.

With `p_bias > 0` insertions mix a sub-channel restricted to
`lattice_biased_sites(x; predicate=bias_predicate, shells=bias_shells)` into
the uniform proposal; the walk's composite Metropolis-Hastings correction
keeps the sampled prior unchanged. `p_bias = 1.0` constructs but warns: the
pure biased channel freezes N whenever the biased set is empty, so the
uniform sub-channel is what repairs ergodicity.
"""
struct MCGrandCanonicalMoves <: MCRoutine
    p_move::Float64
    p_insert::Float64
    clusters_freq::Int
    swaps_freq::Int
    initial_cluster_p::Float64
    target_cluster_accept::Float64
    cluster_adjust_interval::Int
    cluster_p_floor::Float64
    cluster_p_ceiling::Float64
    p_bias::Float64
    bias_predicate::Symbol
    bias_shells::Int
    incremental::Bool
    swap_mode::Symbol
    perturbation_mode::Symbol
    function MCGrandCanonicalMoves(;
            p_move::Float64=0.5,
            p_insert::Float64=0.25,
            clusters_freq::Int=0,
            swaps_freq::Int=1,
            initial_cluster_p::Float64=0.3,
            target_cluster_accept::Float64=0.3,
            cluster_adjust_interval::Int=50,
            cluster_p_floor::Float64=0.01,
            cluster_p_ceiling::Float64=1.0,
            p_bias::Float64=0.0,
            bias_predicate::Symbol=:contact,
            bias_shells::Int=1,
            incremental::Bool=false,
            swap_mode::Symbol=:uniform_pair,
            perturbation_mode::Symbol=:per_proposal)
        if p_move < 0.0 || p_insert < 0.0 || p_move + p_insert > 1.0
            throw(ArgumentError("p_move and p_insert must satisfy 0 <= p_move + p_insert <= 1"))
        end
        if swap_mode !== :uniform_pair && swap_mode !== :occupied_empty
            throw(ArgumentError("unknown swap_mode :$swap_mode; expected :uniform_pair or :occupied_empty"))
        end
        MonteCarloMoves._check_perturbation_mode(perturbation_mode)
        if !(0.0 <= p_bias <= 1.0)
            throw(ArgumentError("p_bias must satisfy 0 <= p_bias <= 1"))
        end
        if bias_predicate !== :contact && bias_predicate !== :cavity
            throw(ArgumentError("unknown bias_predicate :$bias_predicate; expected :contact or :cavity"))
        end
        if bias_shells < 1
            throw(ArgumentError("bias_shells must be >= 1, got $bias_shells"))
        end
        if p_bias == 1.0
            @warn "p_bias = 1.0: the pure biased insertion channel freezes N whenever " *
                  "the biased set is empty (every insertion becomes a null proposal and " *
                  "the matching deletions auto-reject); keep p_bias < 1 so the uniform " *
                  "sub-channel repairs ergodicity."
        end
        new(p_move, p_insert, clusters_freq, swaps_freq,
            initial_cluster_p, target_cluster_accept, cluster_adjust_interval,
            cluster_p_floor, cluster_p_ceiling,
            p_bias, bias_predicate, bias_shells, incremental, swap_mode, perturbation_mode)
    end
end

"""
    mutable struct GrandCanonicalNestedSamplingParameters <: SamplingParameters

Parameters for grand-canonical nested sampling on lattice systems.

The grand potential Ω = E − μN is used as the sorting quantity. Walkers have
variable particle count N, and the NS loop records (Ω, E, N) per iteration
for thermodynamic reweighting.

# Fields
- `mc_steps::Int64`: MCMC steps per replacement walker.
- `chemical_potential::Float64`: Chemical potential μ (unitless, in energy units of the Hamiltonian).
- `energy_perturbation::Float64`: Perturbation to break energy degeneracies.
- `random_seed::Int64`: Seed for the random number generator.
- `fail_count::Int64`: Consecutive steps whose walk accepted no move (their
  unmoved clones are kept when an offset puts them below the ceiling).
- `allowed_fail_count::Int64`: Maximum consecutive failures before warning.
- `init_occupation_p::Float64`: Per-site occupation probability for initial walkers.
- `n_max::Int64`: Upper bound on particle count per walker.
- `cluster_p::Float64`: Current cluster growth probability (mutable runtime state).
- `cluster_accepted::Float64`: Accepted cluster moves in current adjustment window.
- `cluster_total::Float64`: Total cluster moves attempted in current adjustment window.
- `cluster_p_history::Vector{Float64}`: Trajectory of cluster_p after each adjustment.
- `cluster_accept_history::Vector{Float64}`: Acceptance rate at each adjustment.
- `cluster_adjust_iterations::Vector{Int}`: NS iteration index at each adjustment.
- `move_stats::Dict{Symbol,Int}`: Run-total per-move-type attempt/accept counters
  accumulated from every decorrelation walk (keys match the walk's `move_stats`
  NamedTuple; cleared once at run start, never window-reset).
"""
mutable struct GrandCanonicalNestedSamplingParameters <: SamplingParameters
    mc_steps::Int64
    chemical_potential::Float64
    energy_perturbation::Float64
    random_seed::Int64
    fail_count::Int64
    allowed_fail_count::Int64
    init_occupation_p::Float64
    n_max::Int64
    cluster_p::Float64
    cluster_accepted::Float64
    cluster_total::Float64
    cluster_p_history::Vector{Float64}
    cluster_accept_history::Vector{Float64}
    cluster_adjust_iterations::Vector{Int}
    move_stats::Dict{Symbol,Int}
end

"""
    GrandCanonicalNestedSamplingParameters(;
        mc_steps=100, chemical_potential=0.0, energy_perturbation=1e-12,
        random_seed=1234, fail_count=0, allowed_fail_count=10,
        init_occupation_p=0.5, n_max=typemax(Int64),
        cluster_p=0.3, cluster_accepted=0.0, cluster_total=0.0,
        cluster_p_history=Float64[], cluster_accept_history=Float64[],
        cluster_adjust_iterations=Int[], move_stats=Dict{Symbol,Int}())

Convenience constructor for `GrandCanonicalNestedSamplingParameters`.

The `n_max` parameter sets an upper bound on the number of particles per walker.
Insertions are rejected when N ≥ n_max. Default is `typemax(Int64)` (no cap).

The `cluster_*` fields are mutable runtime state for adaptive cluster move tuning.
They are initialized from the static configuration on `MCGrandCanonicalMoves` at
the start of `grand_canonical_nested_sampling` when `clusters_freq > 0`.

`move_stats` holds run-total per-move-type attempt/accept counters accumulated
from every decorrelation walk (keys match the walk's `move_stats` NamedTuple;
never window-reset, cleared once at the start of each run).
"""
function GrandCanonicalNestedSamplingParameters(;
    mc_steps::Int64=100,
    chemical_potential::Float64=0.0,
    energy_perturbation::Float64=1e-12,
    random_seed::Int64=1234,
    fail_count::Int64=0,
    allowed_fail_count::Int64=10,
    init_occupation_p::Float64=0.5,
    n_max::Int64=typemax(Int64),
    cluster_p::Float64=0.3,
    cluster_accepted::Float64=0.0,
    cluster_total::Float64=0.0,
    cluster_p_history::Vector{Float64}=Float64[],
    cluster_accept_history::Vector{Float64}=Float64[],
    cluster_adjust_iterations::Vector{Int}=Int[],
    move_stats::Dict{Symbol,Int}=Dict{Symbol,Int}(),
)
    GrandCanonicalNestedSamplingParameters(
        mc_steps, chemical_potential, energy_perturbation,
        random_seed, fail_count, allowed_fail_count,
        init_occupation_p, n_max,
        cluster_p, cluster_accepted, cluster_total,
        cluster_p_history, cluster_accept_history, cluster_adjust_iterations,
        move_stats,
    )
end

"""
    sort_by_energy!(liveset::LJAtomWalkers)

Sorts the walkers in the liveset by their energy in descending order.

# Arguments
- `liveset::LJAtomWalkers`: The liveset of walkers to be sorted.

# Returns
- `liveset::LJAtomWalkers`: The sorted liveset.
"""
function sort_by_energy!(liveset::AbstractLiveSet)
    sort!(liveset.walkers, by = x -> x.energy, rev=true)
    # println("after sort ats[1].system_data.energy: ", ats[1].system_data.energy)
    return liveset
end

"""
    update_iter!(liveset::AtomWalkers)

Update the iteration count for each walker in the liveset.

# Arguments
- `liveset::AtomWalkers`: The set of walkers to update.

"""
function update_iter!(liveset::AbstractLiveSet)
    for at in liveset.walkers
        at.iter += 1
    end
end

const _RESERVED_LEDGER_COLUMNS = (:iter, :emax, :omega, :energy, :num_particles, :log_compression, :n_live,
                                  :move_attempted, :move_accepted, :insert_attempted,
                                  :insert_accepted, :delete_attempted, :delete_accepted,
                                  :insert_biased_attempted, :insert_biased_accepted,
                                  :galilean_attempted, :galilean_accepted,
                                  :galilean_reflect_attempted, :galilean_reflect_evals,
                                  :galilean_reflect_accepted, :step_size,
                                  :swap_attempted, :swap_accepted,
                                  :swap_null_attempted, :swap_null_accepted,
                                  :cluster_attempted, :cluster_accepted,
                                  :insert_uniform_attempted, :insert_uniform_accepted)

"""
    _validate_observables(observables, liveset::AbstractLiveSet)

Validate an `observables` specification — a vector of `name::Symbol =>
callback` pairs — for per-dead-point recording in a nested-sampling loop.

Throws `ArgumentError` on an empty list, duplicate names, a name colliding
with a reserved ledger column, or a callback whose probe evaluation on
`liveset.walkers[1].configuration` does not return a `Real`; warns when the
probe value is non-finite (a non-finite observable contributes NaN/Inf to
every weighted average downstream). Callbacks must be pure functions of the
configuration: each is evaluated once here as a probe and once per accepted
iteration on the culled walker.
"""
function _validate_observables(observables::AbstractVector{<:Pair{Symbol,<:Any}},
                               liveset::AbstractLiveSet)
    isempty(observables) && throw(ArgumentError(
        "observables: empty list; pass `nothing` to disable observable recording"))
    names = first.(observables)
    allunique(names) || throw(ArgumentError(
        "observables: duplicate names in $(names)"))
    for name in names
        if name in _RESERVED_LEDGER_COLUMNS
            throw(ArgumentError(
                "observables: name :$name collides with a reserved ledger " *
                "column; reserved names are $(_RESERVED_LEDGER_COLUMNS)"))
        end
    end
    for (name, f) in observables
        probe = f(liveset.walkers[1].configuration)
        probe isa Real || throw(ArgumentError(
            "observables: callback :$name returned a $(typeof(probe)); " *
            "callbacks must return a Real"))
        if !isfinite(Float64(probe))
            @warn "observables: probe evaluation of :$name returned a non-finite value ($probe)"
        end
    end
    return nothing
end

"""
    estimate_temperature(n_walker::Int, n_cull::Int, ediff::Float64)
Estimate the temperature for the nested sampling algorithm from dlog(ω)/dE.
"""
function estimate_temperature(n_walkers::Int, n_cull::Int, ediff::Float64, iter::Int=1)
    ω = (n_cull / (n_walkers + n_cull)) * (n_walkers / (n_walkers + n_cull))^iter
    β = log(ω) / ediff
    kb = 8.617333262145e-5 # eV/K
    T = 1 / (kb * β) # in Kelvin
    return T
end


"""
    _tie_block_length(walkers)

Return the number of leading walkers in an energy-sorted (descending) walker vector whose
energies are bit-exactly equal to the worst walker's energy. A return value of `1` means
the energy ceiling is unique; a larger value means the ceiling sits on an exact energy
plateau (the generic outcome of truncated pair potentials over configuration spaces with
vacuum, where the potential is exactly zero beyond every cutoff sphere).
"""
function _tie_block_length(walkers)
    e1 = walkers[1].energy
    n = 1
    while n < length(walkers) && walkers[n+1].energy == e1
        n += 1
    end
    return n
end

"""
    _unmoved_clone_below(accept::Bool, rate::Real, key, ceiling) -> Bool

Whether an atomistic nested-sampling step keeps the clone of a decorrelation walk that
accepted no move. `accept` and `rate` are the walk kernel's flag and acceptance rate
(the flag before any energy re-anchor), `key` the clone's ordering key after the walk
(its energy, or Ω = E − μN in the ideal-gas-referenced steps) and `ceiling` the key of
the walker being culled. Returns `true` when the walk accepted nothing (`accept` false
and `rate` not positive, `NaN` included for a walk of zero steps) and the key lies
strictly below the ceiling. Every rejected proposal of the atomistic kernels restores
the previous state exactly (positions, particle count and stored energy), so such a
clone is its parent unchanged: a survivor below the ceiling, and therefore a sample of
the constrained prior like any walked clone (a rejected proposal is a move to the same
state, and the walk leaves the constrained prior invariant whatever it accepts).

Discarding the clone and retrying from another parent would select new walkers by
their parents' ability to move: walkers whose walks often fail would be copied too
rarely, biasing the estimated prior masses. A kept clone ties its parent's key exactly;
when the pair reaches the ceiling it is evicted as a block of exact ties by the
plateau-aware machinery of the serial steps (see `nested_sampling_step!`), its rows
charged as ordinary culls because the tie comes from copying (see `_copy_tie_block`). The
strict comparison leaves a clone of a walker tied with the ceiling unkept (the
all-tied fallback, and `MCRandomWalkMaxE`, which walks a copy of the culled walker); the
step then records nothing, as before. Draws no random number.
"""
_unmoved_clone_below(accept::Bool, rate::Real, key, ceiling) =
    !accept && !(rate > 0) && key < ceiling

"""
    _copy_tie_block(walkers, n_tied::Int) -> Bool

Whether the `n_tied` exact ties at the head of a sorted walker vector are copies of one
configuration rather than an atom of the law of the ordering key: every tied walker holds a
bit-identical configuration with at least one free particle. A position vector of continuous
coordinates is reproduced bit for bit only by copying, so such a block is one sample of the
constrained prior held by `n_tied` walkers (a kept clone, its parent and any copies of them).
If the live set holds `m` distinct states, removing one of them lowers `ln X` by `1/m` on
average while `n_tied ≈ n/m`, so the block's total charge is `-n_tied/n`: its rows
are charged as ordinary culls at the block's starting live count (`_tie_eviction_log_t`). The
atom factor `(n_live - 1)/n_live` would instead read `n_tied/n` as a measured prior mass and
over-compress, without bound as copies accumulate.

Two kinds of tie keep the atom charge: the empty configuration, which is one state of positive
prior mass however it arose (no free particle), and tied walkers whose configurations differ
(the vacuum plateau of a truncated potential, or a level of Ω shared by different particle
counts). A block mixing the two keeps it too. The second kind is not always an atom: under a
truncated potential a clone that moved only particles beyond every cutoff ties its parent with
a different configuration, and is charged as an atom though it too is a tie of copying; telling
it apart would need per-walker lineage. Conversely, a block whose walkers are all copies of one
configuration is charged as copies even if that configuration lies on an atom. Called once per block, at
its first eviction: the classification is latched in the parameters so that the rows of a mixed
block keep one charge when only copies remain.
"""
function _copy_tie_block(walkers, n_tied::Int)
    n_tied >= 2 || return false
    head = walkers[1]
    sum(head.list_num_par[.!head.frozen]) > 0 || return false
    head_positions = position(head.configuration, :)
    for k in 2:n_tied
        walkers[k].list_num_par == head.list_num_par || return false
        position(walkers[k].configuration, :) == head_positions || return false
    end
    return true
end

# The charge of one eviction of a plateau block: the atom factor with the shrinking live
# count, or, for a block of copies, an ordinary cull's charge at the block's starting live
# count under the run's compression convention.
_tie_eviction_log_t(n_live::Int, params) = params.plateau_copy_block ?
    _ordinary_cull_log_t(params.plateau_refill_target, params.compression) :
    log((n_live - 1) / n_live)

# Compression conventions charged by the serial atomistic step methods (the reduction-side
# keyword of the same name lives in `AnalysisTools.ωᵢ`). An ordinary cull from n live walkers
# leaves the fraction t ~ Beta(n, 1) of the enclosed prior volume: :geometric charges
# E[ln t] = -1/n (Skilling's convention), :mean charges ln E[t] = ln(n/(n+1)) (the log of the mean
# of t, the historical value). A plateau-tie eviction charges ln((n-1)/n) under both: that factor is a volume-fraction
# estimate (each live point stands for 1/n of the current volume), not a moment of a shrinkage
# variate. The evictions of a block of copies are ordinary culls in this respect (see
# `_copy_tie_block`). The charge is bookkeeping only; no walk, acceptance or ordering decision reads it.
const _COMPRESSION_CONVENTIONS = (:geometric, :mean)

function _check_compression(compression::Symbol)
    compression in _COMPRESSION_CONVENTIONS || throw(ArgumentError(
        "compression must be :geometric or :mean (got :$compression)"))
    return compression
end

function _ordinary_cull_log_t(n_live::Int, compression::Symbol)
    compression === :geometric && return -1.0 / n_live
    compression === :mean && return log(n_live / (n_live + 1))
    # the constructors validate the field, but the structs are mutable: a value set afterwards
    # must not be charged silently as either convention
    _check_compression(compression)
end

"""
    nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutine)

Perform a single step of the nested sampling algorithm using the Monte Carlo random walk routine.

Exact energy ties at the ceiling (an energy plateau) are handled with plateau-aware
compression following Fowlie, Handley and Su, Mon. Not. R. Astron. Soc. 503, 1199 (2021):
when two or more live walkers tie the ceiling bit-exactly, the tied walkers are evicted
one by one without replacement, each eviction compressing the prior volume by
`(n_live - 1)/n_live` with the shrinking live count, and the live set is refilled by
cloning and decorrelating survivors below the plateau only once the last tied walker has
been evicted. The exception is a block of copies of one configuration, a tie of copying and
not an atom of the energy law (see `_copy_tie_block`), whose evictions are charged as
ordinary culls at the block's starting live count. A normal (unique-ceiling) cull is charged according to
`ns_params.compression`: `-1/n_live` under the default `:geometric` (the mean of `ln t`
for the shrinkage factor `t ~ Beta(n_live, 1)`, Skilling's convention) or
`log(n_live/(n_live + 1))` under `:mean` (the log of the mean of `t`, the historical charge). The
per-cull log-compression is returned as a fifth value and recorded by the
[`nested_sampling`](@ref) driver in a `log_compression` ledger column, beside an `n_live`
column holding the live count the cull was made from (so a ledger converts between the
conventions exactly, tie blocks and short refills included, a copy block's rows through the
`n_live` of the block's first row); the column is consumed by
the log-compression method of `ωᵢ`. For tie-free ledgers the column is uniformly `-1/K`
(`:geometric`) or `log(K/(K+1))` (`:mean`), and the iteration-based `ωᵢ` with the matching
`compression` keyword gives the same weights. One documented
corner keeps the previous semantics: if the ENTIRE live set ties (every walker on the
plateau), no survivor samples the sub-plateau region, so the step falls back to the
ordinary clone-and-walk cull with replacement, charged as an ordinary cull under
`ns_params.compression`; the plateau under-compression bias of that corner is confined to runs whose live set is
entirely on a plateau, which for an i.i.d. initialization occurs with probability
`f^K` for plateau prior fraction `f` (about 1% at `f = 0.91`, `K = 48`, but about 21%
at `K = 16` — raise `K` when the vacuum fraction is large). This plateau handling
applies to the two SERIAL `MCRoutine` step methods (`AtomWalkers` and
`LJSurfaceWalkers`); the parallel, distributed, and mixed-moves step methods keep the
previous fixed-compression semantics and their ledgers carry no `log_compression`
column.

A clone whose decorrelation walk accepted no move (in the ordinary cull and in the
plateau refill alike) is kept when it lies strictly below the ceiling: it is then a copy of
a survivor below the ceiling and so a sample of the constrained prior (see
`_unmoved_clone_below`). Discarding it and
cloning another survivor instead would under-copy walkers whose walks rarely move. The
kept clone ties its parent's energy exactly, and the pair is later evicted as a block
of exact ties, charged as ordinary culls (see `_copy_tie_block`). `fail_count` still counts consecutive walks that
accepted no move, so the driver's step-size reset fires on the same condition as
before. A walk that accepted moves but whose clone does not end strictly below the
ceiling (the re-anchor check of the external-field walk) records nothing, as before.

# Arguments
- `liveset::AtomWalkers`: The set of atom walkers.
- `ns_params::NestedSamplingParameters`: The parameters for nested sampling.
- `mc_routine::MCRoutine`: The Monte Carlo routine for generating new samples. See [`MCRoutine`](@ref).

# Returns
- `iter`: The iteration number after the step.
- `emax`: The highest energy recorded during the step.
- `liveset`: The updated set of atom walkers.
- `ns_params`: The updated nested sampling parameters.
- `log_t`: The log of the prior-volume compression factor charged for this cull
  (`missing` when no walker was culled).
"""
function nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutine; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    # Validate the routine before any walker is touched: the plateau branch below
    # evicts without running a walk, so an unsupported routine or dimension must
    # error here rather than silently evicting on tie steps.
    mc_routine isa Union{MCRandomWalkMaxE, MCRandomWalkClone} || error("Unsupported MCRoutine type: $mc_routine")
    length(mc_routine.dims) in (2, 3) || error("Unsupported dimensions: $(mc_routine.dims)")
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,typeof(0.0u"eV")} = liveset.walkers[1].energy
    log_t::Union{Missing,Float64} = missing
    n_live = length(ats)
    n_tied = _tie_block_length(ats)
    if (n_tied >= 2 || ns_params.plateau_refill_target != 0) && n_tied < n_live
        # Plateau block: evict the worst tied walker without replacement
        # (Fowlie-Handley-Su), charging (n_live - 1)/n_live with the shrinking
        # live count (a block of copies: an ordinary cull's charge at its starting
        # live count, `_copy_tie_block`). With the refill target set and a unique ceiling, this is
        # the last tied walker of the block: evict it, then refill.
        if ns_params.plateau_refill_target == 0
            ns_params.plateau_refill_target = n_live
            ns_params.plateau_copy_block = _copy_tie_block(ats, n_tied)
        end
        popfirst!(ats)
        update_iter!(liveset)
        iter = liveset.walkers[1].iter
        log_t = _tie_eviction_log_t(n_live, ns_params)
        if n_tied == 1
            # The plateau is exhausted: refill by cloning survivors and
            # decorrelating strictly below the plateau energy (volume-neutral;
            # no ledger row), then clear the block state.
            refill_fails = 0
            while length(ats) < ns_params.plateau_refill_target && refill_fails < ns_params.allowed_fail_count
                # The refill walk uses the routine's own dimension constraint so
                # refilled clones stay on the constrained prior manifold.
                if length(mc_routine.dims) == 3
                    accept_r, rate_r, at_r = MC_random_walk!(ns_params.mc_steps, deepcopy(rand(ats)), lj, ns_params.step_size, emax)
                else
                    accept_r, rate_r, at_r = MC_random_walk_2D!(ns_params.mc_steps, deepcopy(rand(ats)), lj, ns_params.step_size, emax; dims=mc_routine.dims)
                end
                # a clone whose walk accepted no move is kept (`_unmoved_clone_below`)
                if accept_r || _unmoved_clone_below(accept_r, rate_r, at_r.energy, emax)
                    push!(ats, at_r)
                else
                    refill_fails += 1
                end
            end
            length(ats) < ns_params.plateau_refill_target && @warn "Plateau refill left the live set at $(length(ats)) of $(ns_params.plateau_refill_target) walkers after $(refill_fails) failed decorrelation attempts; subsequent culls are charged with the actual live count."
            ns_params.plateau_refill_target = 0
            ns_params.plateau_copy_block = false
        end
        return iter, emax, liveset, ns_params, log_t
    end
    if mc_routine isa MCRandomWalkMaxE
        to_walk = deepcopy(ats[1])
    elseif mc_routine isa MCRandomWalkClone
        to_walk = deepcopy(rand(ats[2:end]))
    else
        error("Unsupported MCRoutine type: $mc_routine")
    end
    if length(mc_routine.dims) == 3
        accept, rate, at = MC_random_walk!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax)
    elseif length(mc_routine.dims) == 2
        accept, rate, at = MC_random_walk_2D!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax; dims=mc_routine.dims)
        # @info "Doing a 2D random walk"
    elseif length(mc_routine.dims) == 1
        error("Unsupported dimensions: $(mc_routine.dims)")
    end
    # accept, rate, at = MC_random_walk!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax)
    # @info "iter: $(liveset.walkers[1].iter), acceptance rate: $(round(rate; sigdigits=4)), emax: $(round(typeof(1.0u"eV"), emax; sigdigits=10)), is_accepted: $accept, step_size: $(round(ns_params.step_size; sigdigits=4))"
    # Driver-side counter synthesis, no kernel change: the kernel attempts a
    # displacement every step and returns the rate as an integer ratio over
    # exactly mc_steps steps, so the rounding recovers the acceptance count
    # bit-exactly. Refill walks above are deliberately not accumulated.
    _accumulate_move_stats!(ns_params,
        (move_attempted=ns_params.mc_steps,
         move_accepted=round(Int, rate * ns_params.mc_steps)))
    # A clone whose walk accepted no move is kept (`_unmoved_clone_below`);
    # `fail_count` still counts consecutive walks that accepted no move
    if accept || _unmoved_clone_below(accept, rate, at.energy, emax)
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = accept ? 0 : ns_params.fail_count + 1
        iter = liveset.walkers[1].iter
        log_t = _ordinary_cull_log_t(n_live, ns_params.compression)
    else
        # @warn "Failed to accept MC move"
        emax = missing
        ns_params.fail_count += 1
    end
    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax, liveset, ns_params, log_t
end

"""
    nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutineParallel)
Perform a single step of the nested sampling algorithm using the parallel Monte Carlo random walk routine.
# Arguments
- `liveset::AtomWalkers`: The set of atom walkers.
- `ns_params::NestedSamplingParameters`: The parameters for nested sampling.
- `mc_routine::MCRoutineParallel`: The parallel Monte Carlo routine for generating new samples. See [`MCRoutineParallel`](@ref).
# Returns
- `iter`: The iteration number after the step.
- `emax`: The highest energy recorded during the step.
- `liveset`: The updated set of atom walkers.
- `ns_params`: The updated nested sampling parameters.
"""
function nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCDistributed; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    iter::Union{Missing,Int} = missing
    emax::Union{Vector{Missing},Vector{typeof(0.0u"eV")}} = [liveset.walkers[i].energy for i in 1:nworkers()]

    to_walk_inds = sample(2:length(ats), nworkers(); replace=false)
    # println("to_walk_inds: ", to_walk_inds) # DEBUG
    
    to_walks = deepcopy.(ats[to_walk_inds])

    if length(mc_routine.dims) == 3
        random_walk_function = MC_random_walk!
        walk_kwargs = NamedTuple()
    elseif length(mc_routine.dims) == 2
        random_walk_function = MC_random_walk_2D!
        walk_kwargs = (dims = mc_routine.dims,)
    else
        error("Unsupported dimensions: $(mc_routine.dims)")
    end

    mc_steps_per_worker = ceil(Int, ns_params.mc_steps / nworkers()) # distribute the total MC steps among workers

    walking = [remotecall(random_walk_function, workers()[i], mc_steps_per_worker, to_walk, lj, ns_params.step_size, emax[mc_routine.n_cull]; walk_kwargs...) for (i,to_walk) in enumerate(to_walks)]
    walked = fetch.(walking)
    finalize.(walking) # finalize the remote calls, clear the memory

    accepted_rates = [x[2] for x in walked]
    rate = mean(accepted_rates)

    # sort!(walked, by = x -> x[3].energy, rev=true)
    # filter!(x -> x[1], walked) # remove the failed ones
    accepted_inds = findall(x -> x[1]==1, walked)

    if length(accepted_inds) < mc_routine.n_cull # if not enough accepted walkers
        ns_params.fail_count += 1
        emax = [missing]
        return iter, emax[end], liveset, ns_params
    else
        # pick one from the accepted ones
        picked = sample(accepted_inds, mc_routine.n_cull; replace=false)
        for (i, ind) in enumerate(picked)
            ats[i] = walked[ind][3]
        end
        # println("picked: ", picked) # DEBUG
        # remove the picked one from accepted_inds
        filter!(x -> x ∉ picked, accepted_inds)
        # println("remaining accepted_inds: ", accepted_inds) # DEBUG

        if !isempty(accepted_inds)
            for i in accepted_inds
                ats[to_walk_inds[i]] = walked[i][3]
                # println("Updating ats at index $(to_walk_inds[i])") # DEBUG
            end
        end
    end

    update_iter!(liveset)
    ns_params.fail_count = 0
    iter = liveset.walkers[1].iter

    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax[mc_routine.n_cull], liveset, ns_params
end

function nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutineParallel; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    iter::Union{Missing,Int} = missing
    emax::Union{Vector{Missing},Vector{typeof(0.0u"eV")}} = [liveset.walkers[i].energy for i in 1:nworkers()]

    if mc_routine isa MCRandomWalkMaxEParallel
        to_walk_inds = 1:nworkers()
    elseif mc_routine isa MCRandomWalkCloneParallel
        to_walk_inds = sample(2:length(ats), nworkers(); replace=false)
    end
    
    to_walks = deepcopy.(ats[to_walk_inds])

    if length(mc_routine.dims) == 3
        random_walk_function = MC_random_walk!
        walk_kwargs = NamedTuple()
    elseif length(mc_routine.dims) == 2
        random_walk_function = MC_random_walk_2D!
        walk_kwargs = (dims = mc_routine.dims,)
    else
        error("Unsupported dimensions: $(mc_routine.dims)")
    end


    walking = [remotecall(random_walk_function, workers()[i], ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax[end]; walk_kwargs...) for (i,to_walk) in enumerate(to_walks)]
    walked = fetch.(walking)
    finalize.(walking) # finalize the remote calls, clear the memory

    accepted_rates = [x[2] for x in walked]
    rate = mean(accepted_rates)

    if prod([x[1] for x in walked]) == 0 # if any of the walkers failed
        ns_params.fail_count += 1
        emax = [missing]
        return iter, emax[end], liveset, ns_params
    end

    # sort!(walked, by = x -> x[3].energy, rev=true)
    # filter!(x -> x[1], walked) # remove the failed ones

    for (i, at) in enumerate(walked)
        ats[i] = at[3]
    end

    update_iter!(liveset)
    ns_params.fail_count = 0
    iter = liveset.walkers[1].iter

    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax[end], liveset, ns_params
end

function nested_sampling_step!(liveset::LJSurfaceWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutineParallel; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    iter::Union{Missing,Int} = missing
    emax::Union{Vector{Missing},Vector{typeof(0.0u"eV")}} = [liveset.walkers[i].energy for i in 1:nworkers()]

    if mc_routine isa MCRandomWalkMaxEParallel
        to_walk_inds = 1:nworkers()
    elseif mc_routine isa MCRandomWalkCloneParallel
        to_walk_inds = sample(2:length(ats), nworkers(); replace=false)
    end
    
    to_walks = deepcopy.(ats[to_walk_inds])

    if length(mc_routine.dims) == 3
        random_walk_function = MC_random_walk!
    else
        # The surface walks are 3D-only, matching the serial surface step's
        # restriction: a length-2 dims would select a walk method with no
        # surface variant and fail as a MethodError on the worker.
        error("Unsupported dimensions: $(mc_routine.dims)")
    end


    walking = [remotecall(random_walk_function, workers()[i], ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax[end], liveset.surface) for (i,to_walk) in enumerate(to_walks)]
    walked = fetch.(walking)
    finalize.(walking) # finalize the remote calls, clear the memory

    accepted_rates = [x[2] for x in walked]
    rate = mean(accepted_rates)

    if prod([x[1] for x in walked]) == 0 # if any of the walkers failed
        ns_params.fail_count += 1
        emax = [missing]
        return iter, emax[end], liveset, ns_params
    end

    # sort!(walked, by = x -> x[3].energy, rev=true)
    # filter!(x -> x[1], walked) # remove the failed ones

    for (i, at) in enumerate(walked)
        ats[i] = at[3]
    end

    update_iter!(liveset)
    ns_params.fail_count = 0
    iter = liveset.walkers[1].iter

    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax[end], liveset, ns_params
end

"""
    nested_sampling_step!(liveset::LJSurfaceWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutine)

Serial nested-sampling step for surface livesets. Identical to the `AtomWalkers` serial
method — including the plateau-aware handling of exact energy ties, the fifth
`log_t` return value, and the all-tied fallback documented there — except that every
decorrelation and refill walk carries the frozen surface and only `dims == [1, 2, 3]`
is supported.
"""
function nested_sampling_step!(liveset::LJSurfaceWalkers, ns_params::NestedSamplingParameters, mc_routine::MCRoutine; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    # Validate the routine before any walker is touched (the plateau branch below
    # evicts without running a walk); this method's walks are 3D-only.
    mc_routine isa Union{MCRandomWalkMaxE, MCRandomWalkClone} || error("Unsupported MCRoutine type: $mc_routine")
    length(mc_routine.dims) == 3 || error("Unsupported dimensions: $(mc_routine.dims)")
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,typeof(0.0u"eV")} = liveset.walkers[1].energy
    log_t::Union{Missing,Float64} = missing
    n_live = length(ats)
    n_tied = _tie_block_length(ats)
    if (n_tied >= 2 || ns_params.plateau_refill_target != 0) && n_tied < n_live
        # Plateau block: evict the worst tied walker without replacement
        # (Fowlie-Handley-Su); see the AtomWalkers method docstring.
        if ns_params.plateau_refill_target == 0
            ns_params.plateau_refill_target = n_live
            ns_params.plateau_copy_block = _copy_tie_block(ats, n_tied)
        end
        popfirst!(ats)
        update_iter!(liveset)
        iter = liveset.walkers[1].iter
        log_t = _tie_eviction_log_t(n_live, ns_params)
        if n_tied == 1
            refill_fails = 0
            while length(ats) < ns_params.plateau_refill_target && refill_fails < ns_params.allowed_fail_count
                accept_r, rate_r, at_r = MC_random_walk!(ns_params.mc_steps, deepcopy(rand(ats)), lj, ns_params.step_size, emax, liveset.surface)
                # a clone whose walk accepted no move is kept (`_unmoved_clone_below`)
                if accept_r || _unmoved_clone_below(accept_r, rate_r, at_r.energy, emax)
                    push!(ats, at_r)
                else
                    refill_fails += 1
                end
            end
            length(ats) < ns_params.plateau_refill_target && @warn "Plateau refill left the live set at $(length(ats)) of $(ns_params.plateau_refill_target) walkers after $(refill_fails) failed decorrelation attempts; subsequent culls are charged with the actual live count."
            ns_params.plateau_refill_target = 0
            ns_params.plateau_copy_block = false
        end
        return iter, emax, liveset, ns_params, log_t
    end
    if mc_routine isa MCRandomWalkMaxE
        to_walk = deepcopy(ats[1])
    elseif mc_routine isa MCRandomWalkClone
        to_walk = deepcopy(rand(ats[2:end]))
    else
        error("Unsupported MCRoutine type: $mc_routine")
    end
    if length(mc_routine.dims) == 3
        accept, rate, at = MC_random_walk!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax, liveset.surface)
    else
        error("Unsupported dimensions: $(mc_routine.dims)")
    end
    # accept, rate, at = MC_random_walk!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax)
    # @info "iter: $(liveset.walkers[1].iter), acceptance rate: $(round(rate; sigdigits=4)), emax: $(round(typeof(1.0u"eV"), emax; sigdigits=10)), is_accepted: $accept, step_size: $(round(ns_params.step_size; sigdigits=4))"
    # A clone whose walk accepted no move is kept (`_unmoved_clone_below`)
    if accept || _unmoved_clone_below(accept, rate, at.energy, emax)
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = accept ? 0 : ns_params.fail_count + 1
        iter = liveset.walkers[1].iter
        log_t = _ordinary_cull_log_t(n_live, ns_params.compression)
    else
        # @warn "Failed to accept MC move"
        emax = missing
        ns_params.fail_count += 1
    end
    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax, liveset, ns_params, log_t
end

"""
    nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCMixedMoves)

Perform a single step of the nested sampling algorithm using the Monte Carlo mixed moves routine.
By default, this routine performs parallel decorrelation of multiple walkers.

Arguments
- `liveset::AtomWalkers`: The set of atom walkers.
- `ns_params::NestedSamplingParameters`: The parameters for nested sampling.
- `mc_routine::MCMixedMoves`: The Monte Carlo mixed moves routine.

Returns
- `iter`: The iteration number after the step.
- `emax`: The highest energy recorded during the step.
- `liveset`: The updated set of atom walkers.
- `ns_params`: The updated nested sampling parameters.

Note
- To invoke the parallel version of this routine, use `MCMixedMovesParallel` as the `mc_routine` argument.
- A clone whose walk accepted no move is kept when it lies strictly below the ceiling
  (see `_unmoved_clone_below`); this method has no plateau-aware tie handling, so the
  kept clone and its parent are later culled one after the other as ordinary culls.
"""
function nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCMixedMoves; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,typeof(0.0u"eV")} = liveset.walkers[1].energy
    to_walk = deepcopy(rand(ats[2:end]))

    accept, rate, at = MC_mixed_moves!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax, [mc_routine.walks_freq, mc_routine.swaps_freq])

    # accept, rate, at = MC_random_walk!(ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax)
    # @info "iter: $(liveset.walkers[1].iter), acceptance rate: $(round(rate; sigdigits=4)), emax: $(round(typeof(1.0u"eV"), emax; sigdigits=10)), is_accepted: $accept, step_size: $(round(ns_params.step_size; sigdigits=4))"
    # A clone whose walk accepted no move is kept (`_unmoved_clone_below`)
    if accept || _unmoved_clone_below(accept, rate, at.energy, emax)
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = accept ? 0 : ns_params.fail_count + 1
        iter = liveset.walkers[1].iter
    else
        # @warn "Failed to accept MC move"
        emax = missing
        ns_params.fail_count += 1
    end
    adjust_step_size(ns_params, rate; range=ns_params.accept_range)

    return iter, emax, liveset, ns_params
end

function nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCMixedMovesParallel; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    lj = liveset.potential
    iter::Union{Missing,Int} = missing
    emax::Union{Vector{Missing},Vector{typeof(0.0u"eV")}} = [liveset.walkers[i].energy for i in 1:nworkers()]

    to_walk_inds = sample(2:length(ats), nworkers(); replace=false)
    # println("to_walk_inds: ", to_walk_inds) # DEBUG
    
    to_walks = deepcopy.(ats[to_walk_inds])

    walking = [remotecall(MC_mixed_moves!, workers()[i], ns_params.mc_steps, to_walk, lj, ns_params.step_size, emax[1], [mc_routine.walks_freq, mc_routine.swaps_freq]) for (i,to_walk) in enumerate(to_walks)]
    walked = fetch.(walking)
    finalize.(walking) # finalize the remote calls, clear the memory

    accepted_rates = [x[2] for x in walked]
    rate = mean(accepted_rates)

    # sort!(walked, by = x -> x[3].energy, rev=true)
    # filter!(x -> x[1], walked) # remove the failed ones
    accepted_inds = findall(x -> x[1]==1, walked)

    if length(accepted_inds) == 0 # if all of the walkers failed
        ns_params.fail_count += 1
        emax = [missing]
        return iter, emax[end], liveset, ns_params
    else
        # pick one from the accepted ones
        picked = rand(accepted_inds)
        ats[1] = walked[picked][3]
        # println("picked: ", picked) # DEBUG
        # remove the picked one from accepted_inds
        filter!(x -> x != picked, accepted_inds)
        # println("remaining accepted_inds: ", accepted_inds) # DEBUG

        if !isempty(accepted_inds)
            for i in accepted_inds
                ats[to_walk_inds[i]] = walked[i][3]
                # println("Updating ats at index $(to_walk_inds[i])") # DEBUG
            end
        end
    end

    update_iter!(liveset)
    ns_params.fail_count = 0
    iter = liveset.walkers[1].iter

    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax[1], liveset, ns_params
end

"""
    nested_sampling_step!(liveset::LatticeGasWalkers, ns_params::NestedSamplingParameters, mc_routine::MCMixedMoves)

Perform a single step of the nested sampling algorithm using a mix of geometric cluster moves and local swap moves.

The total `mc_steps` from `ns_params` are split between cluster moves and local swaps according to `clusters_freq` and
`walks_freq` in the `mc_routine`. Cluster moves use `geometric_cluster_swap!` with growth probability `ns_params.cluster_p`,
which is adaptively tuned to maintain `mc_routine.target_cluster_accept`. Local swaps use the standard `lattice_random_walk!`.
A clone whose walk accepted no move is kept with a redrawn tie-breaking offset (see `_keep_unmoved_clone!`).

## Arguments
- `liveset::LatticeGasWalkers`: The liveset of lattice gas walkers.
- `ns_params::NestedSamplingParameters`: The parameters for nested sampling.
- `mc_routine::MCMixedMoves`: The mixed moves routine with cluster and local swap frequencies.

## Returns
- `iter`: The iteration number of the liveset after the step.
- `emax`: The maximum energy of the liveset after the step.
- `liveset::LatticeGasWalkers`: The updated liveset.
- `ns_params::NestedSamplingParameters`: The updated parameters.
"""
function nested_sampling_step!(liveset::LatticeGasWalkers,
                               ns_params::NestedSamplingParameters,
                               mc_routine::MCMixedMoves;
                               ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    h = liveset.hamiltonian
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,Float64} = liveset.walkers[1].energy.val

    # Clone a random non-worst walker (shared geometry, own occupancies)
    to_walk = _clone_walker_shared_geometry(rand(ats[2:end]))

    # Compute move counts from frequencies
    total_freq = mc_routine.walks_freq + mc_routine.clusters_freq
    n_local = round(Int, ns_params.mc_steps * mc_routine.walks_freq / max(total_freq, 1))
    n_cluster = ns_params.mc_steps - n_local

    # Apply cluster moves
    cluster_accepted = false
    cluster_rate = 0.0
    if n_cluster > 0
        cluster_accepted, cluster_rate, to_walk = MC_cluster_walk!(
            n_cluster, to_walk, h, emax, ns_params.cluster_p;
            energy_perturb=ns_params.energy_perturbation,
            perturbation_mode=mc_routine.perturbation_mode)
    end

    # Apply local swap moves
    local_accepted = false
    local_rate = 0.0
    if n_local > 0
        local_accepted, local_rate, to_walk = MC_random_walk!(
            n_local, to_walk, h, emax;
            energy_perturb=ns_params.energy_perturbation,
            incremental=mc_routine.incremental,
            perturbation_mode=mc_routine.perturbation_mode)
    end

    accept = cluster_accepted || local_accepted
    # A walk that accepted no move keeps its unmoved clone with a redrawn
    # tie-breaking offset (`_keep_unmoved_clone!`); `fail_count` still counts
    # consecutive walks that accepted no move
    moved = accept
    accept = accept || _keep_unmoved_clone!(to_walk, h, emax, ns_params.energy_perturbation)
    if accept
        push!(ats, to_walk)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = moved ? 0 : ns_params.fail_count + 1
        iter = liveset.walkers[1].iter
    else
        emax = missing
        ns_params.fail_count += 1
    end

    # Accumulate cluster acceptance stats for adaptive tuning
    if n_cluster > 0
        ns_params.cluster_accepted += cluster_rate * n_cluster
        ns_params.cluster_total += n_cluster
        if mc_routine.cluster_adjust_interval > 0 &&
           ns_params.cluster_total >= mc_routine.cluster_adjust_interval * n_cluster
            window_rate = ns_params.cluster_accepted / max(ns_params.cluster_total, 1.0)
            adjust_cluster_p(ns_params, window_rate, ns_iteration;
                             target=mc_routine.target_cluster_accept,
                             floor=mc_routine.cluster_p_floor,
                             ceiling=mc_routine.cluster_p_ceiling)
            ns_params.cluster_accepted = 0.0
            ns_params.cluster_total = 0.0
        end
    end

    return iter, emax * unit(liveset.walkers[1].energy), liveset, ns_params
end

"""
    nested_sampling_step!(liveset::LatticeGasWalkers, ns_params::LatticeNestedSamplingParameters, mc_routine::MCRoutine)

Perform a single step of the nested sampling algorithm.

This function takes a `liveset` of lattice gas walkers, `ns_params` containing the parameters for nested sampling, and `mc_routine` representing the Monte Carlo
routine for generating new samples. It performs a single step of the nested sampling algorithm by updating the liveset with a new walker.
Under `MCRandomWalkClone`, a clone whose walk accepted no move is kept with a redrawn tie-breaking offset (see
`_keep_unmoved_clone!`); under `MCRandomWalkMaxE`, which walks a copy of the culled walker, such a step records nothing.

## Arguments
- `liveset::LatticeGasWalkers`: The liveset of lattice gas walkers.
- `ns_params::LatticeNestedSamplingParameters`: The parameters for nested sampling.
- `mc_routine::MCRoutine`: The Monte Carlo routine for generating new samples.

## Returns
- `iter`: The iteration number of the liveset after the step.
- `emax`: The maximum energy of the liveset after the step.
"""
function nested_sampling_step!(liveset::LatticeGasWalkers,
                               ns_params::NestedSamplingParameters,
                               mc_routine::MCRoutine;
                               ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    h = liveset.hamiltonian
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,Float64} = liveset.walkers[1].energy.val
    if mc_routine isa MCRandomWalkMaxE
        to_walk = _clone_walker_shared_geometry(ats[1])
    elseif mc_routine isa MCRandomWalkClone
        to_walk = _clone_walker_shared_geometry(rand(ats[2:end]))
    else
        error("Unsupported MCRoutine type: $mc_routine")
    end
    accept, rate, at = MC_random_walk!(ns_params.mc_steps, to_walk, h, emax; energy_perturb=ns_params.energy_perturbation)

    # @info "iter: $(liveset.walkers[1].iter), acceptance rate: $rate, emax: $emax, is_accepted: $accept"
    # A clone of a surviving walker whose walk accepted no move is kept with a
    # redrawn tie-breaking offset (`_keep_unmoved_clone!`); MCRandomWalkMaxE
    # walks a copy of the culled walker, which is not below the ceiling
    moved = accept
    if !accept && mc_routine isa MCRandomWalkClone
        accept = _keep_unmoved_clone!(at, h, emax, ns_params.energy_perturbation)
    end
    if accept
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = moved ? 0 : ns_params.fail_count + 1
        iter = liveset.walkers[1].iter
    else
        # @warn "Failed to accept MC move"
        emax = missing
        ns_params.fail_count += 1
    end
    # adjust_step_size(ns_params, rate)
    return iter, emax * unit(liveset.walkers[1].energy), liveset, ns_params
end

"""
    nested_sampling_step!(liveset::LatticeGasWalkers, ns_params::LatticeNestedSamplingParameters, mc_routine::MCNewSample)

Perform a single step of the nested sampling algorithm.

This function takes a `liveset` of lattice gas walkers, `ns_params` containing the parameters for nested sampling, and `mc_routine` representing the Monte Carlo routine for generating new samples. It performs a single step of the nested sampling algorithm by updating the liveset with a new walker.

## Arguments
- `liveset::LatticeGasWalkers`: The liveset of lattice gas walkers.
- `ns_params::LatticeNestedSamplingParameters`: The parameters for nested sampling.
- `mc_routine::MCNewSample`: The Monte Carlo routine for generating new samples.

## Returns
- `iter`: The iteration number of the liveset after the step.
- `emax`: The maximum energy of the liveset after the step.
- `liveset::LatticeGasWalkers`: The updated liveset after the step.
- `ns_params::LatticeNestedSamplingParameters`: The updated nested sampling parameters after the step.
"""
function nested_sampling_step!(liveset::LatticeGasWalkers,
                               ns_params::NestedSamplingParameters,
                               mc_routine::MCNewSample;
                               ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    h = liveset.hamiltonian
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,Float64} = liveset.walkers[1].energy.val

    to_walk = deepcopy(ats[1])

    accept, at = MC_new_sample!(to_walk, h, emax; energy_perturb=ns_params.energy_perturbation)

    # @info "iter: $(liveset.walkers[1].iter), emax: $emax, is_accepted: $accept"
    if accept
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = 0
        iter = liveset.walkers[1].iter
    else
        # @warn "Failed to accept MC move"
        emax = missing
        ns_params.fail_count += 1
    end
    # adjust_step_size(ns_params, rate)
    return iter, emax * unit(liveset.walkers[1].energy), liveset, ns_params
end


function nested_sampling_step!(liveset::LatticeGasWalkers,
                               ns_params::NestedSamplingParameters,
                               mc_routine::MCRejectionSampling;
                               ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    h = liveset.hamiltonian
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,Float64} = liveset.walkers[1].energy.val

    to_walk = deepcopy(ats[1])

    accept, at = MC_rejection_sampling!(to_walk, h, emax; energy_perturb=ns_params.energy_perturbation)

    # @info "iter: $(liveset.walkers[1].iter), emax: $emax, is_accepted: $accept"
    if accept
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = 0
        iter = liveset.walkers[1].iter
    else
        # @warn "Failed to accept MC move"
        emax = missing
        ns_params.fail_count += 1
    end
    # adjust_step_size(ns_params, rate)
    return iter, emax * unit(liveset.walkers[1].energy), liveset, ns_params
end



"""
    nested_sampling(liveset::AbstractLiveSet, ns_params::NestedSamplingParameters, n_steps::Int64, mc_routine::MCRoutine; args...)

Perform a nested sampling loop for a given number of steps.

# Arguments
- `liveset::AbstractLiveSet`: The initial set of walkers.
- `ns_params::NestedSamplingParameters`: The parameters for nested sampling.
- `n_steps::Int64`: The number of steps to perform.
- `mc_routine::MCRoutine`: The Monte Carlo routine to use.
- `observables`: Optional vector of `name::Symbol => callback` pairs. Each
  callback is evaluated on the culled walker's `configuration` at every
  accepted iteration and recorded as an extra `Float64` ledger column named
  `name`, exactly paired with that row's `iter`-keyed prior-volume weight.
  Names must not collide with the built-in ledger columns
  (`$(join(String.(_RESERVED_LEDGER_COLUMNS), ", "))`); callbacks must be
  pure functions of the configuration returning a `Real`. Parallel and
  multi-cull MC routines (`MCRoutineParallel` subtypes) are rejected up
  front with an `ArgumentError`; a bit-exact pairing guard additionally
  raises an error if a step ever culls a different walker than the one the
  row records. The default `nothing` leaves the ledger schema unchanged.
- `dead_point_callback`: Optional function called once per recorded dead
  point as `dead_point_callback(iter, walker)`, immediately after the
  ledger row is pushed, with the same culled walker the row describes
  (protected by the same bit-exact pairing guard as `observables`, which is
  engaged whenever either keyword is supplied). Iterations that record no
  dead point invoke no callback, so the invocation count equals `nrow(df)`.
  The walker is the loop's live object: treat it as read-only and copy
  anything kept, e.g. `copy(walker.configuration.components[1])` or
  `deepcopy(walker.configuration)`. Composes freely with `observables`; the
  surviving live set needs no callback because the loop returns it.
  Parallel and multi-cull MC routines are rejected up front. Typical uses:
  collecting occupation vectors for batch post-processing, and re-evaluating
  each dead point under a second Hamiltonian, whose energies substitute for
  the ledger energy column in the grand-canonical stats functions (the
  prior-volume weights depend only on the iteration index, so the
  substituted column is a valid estimator over the same ladder). The
  default `nothing` changes nothing.
- `record_move_rates::Bool=false`: Per-iteration acceptance and step-size
  ledger, supported for the serial atomistic routines (`MCRandomWalkMaxE`,
  `MCRandomWalkClone`, `MCGalileanWalk`) on an `AtomWalkers` liveset only;
  other liveset or routine types throw up front, since their step methods
  run different kernels. When true the ledger declares `log_compression` and
  `n_live` eagerly, then the routine's rate columns (`move_attempted`/`move_accepted`
  for the random-walk routines, the five Galilean counters for the
  reflective one), then a `step_size` column recording the adapted value at
  each row push; observables follow. Deltas are snapshot-differenced run
  totals: plateau rows record zeros, failed iterations fold into the next
  recorded row, and refill walks are never accumulated. The default keeps
  the shipped schema byte-identically.

# Returns
- `df`: A DataFrame containing the iteration number and maximum energy for each step,
  the per-cull `log_compression` and `n_live` columns for the serial atomistic
  routines, plus one column per requested observable.
- `liveset`: The updated set of walkers.
- `ns_params`: The updated nested sampling parameters.
"""
function nested_sampling(liveset::AbstractLiveSet,
                                ns_params::NestedSamplingParameters,
                                n_steps::Int64,
                                mc_routine::MCRoutine,
                                save_strategy::DataSavingStrategy;
                                observables::Union{Nothing,AbstractVector{<:Pair{Symbol,<:Any}}}=nothing,
                                dead_point_callback::Union{Nothing,Function}=nothing,
                                record_move_rates::Bool=false)
    # Initialize cluster_p and reset counters from MCMixedMoves if applicable
    if mc_routine isa MCMixedMoves && mc_routine.clusters_freq > 0
        ns_params.cluster_p = mc_routine.initial_cluster_p
        ns_params.cluster_accepted = 0.0
        ns_params.cluster_total = 0.0
        empty!(ns_params.cluster_p_history)
        empty!(ns_params.cluster_accept_history)
        empty!(ns_params.cluster_adjust_iterations)
    end
    # Defensive: a parameters object recovered from a run that ended inside a
    # plateau block must not arm a fresh run's first cull as a tie eviction.
    ns_params.plateau_refill_target = 0
    ns_params.plateau_copy_block = false
    empty!(ns_params.move_stats)
    if record_move_rates
        # Both halves of the restriction are load-bearing: the per-iteration
        # ledger relies on the five-value, log-compression-emitting step
        # returns and the counter accumulation of the serial atomistic step
        # methods. Another liveset type (a lattice liveset, or the surface
        # walkers with their own step method) dispatches to a different step
        # even under an allowed routine, so it is rejected up front, before
        # any walker is touched.
        (liveset isa AtomWalkers && !(liveset isa LJSurfaceWalkers) &&
         mc_routine isa Union{MCRandomWalkMaxE,MCRandomWalkClone,MCGalileanWalk}) ||
            throw(ArgumentError(
                "record_move_rates: supported only for the serial atomistic " *
                "routines (MCRandomWalkMaxE, MCRandomWalkClone, " *
                "MCGalileanWalk) on an AtomWalkers liveset"))
    end
    df = DataFrame(iter=Int[], emax=Float64[])
    can_rate_cols = record_move_rates ? _move_rate_columns(mc_routine) : ()
    if record_move_rates
        # Eager column declaration: the allowed routines' step methods all
        # emit log_t, so the lazy log_compression addition below never fires
        # first and the column order is deterministic
        df[!, :log_compression] = Float64[]
        df[!, :n_live] = Int[]
        for name in can_rate_cols
            df[!, name] = Int[]
        end
        df[!, :step_size] = Float64[]
    end
    if observables !== nothing
        mc_routine isa MCRoutineParallel && throw(ArgumentError(
            "observables: parallel/multi-cull MC routines are not supported " *
            "— each accepted iteration culls multiple walkers but records a " *
            "single ledger row, so per-dead-point pairing is undefined"))
        _validate_observables(observables, liveset)
        for (name, _) in observables
            df[!, name] = Float64[]
        end
    end
    if dead_point_callback !== nothing
        mc_routine isa MCRoutineParallel && throw(ArgumentError(
            "dead_point_callback: parallel/multi-cull MC routines are not " *
            "supported — each accepted iteration culls multiple walkers but " *
            "invokes a single callback, so per-dead-point pairing is " *
            "undefined"))
    end
    culled = nothing
    can_rate_prev = record_move_rates ?
        _move_stats_snapshot(ns_params, can_rate_cols) : nothing
    for i in 1:n_steps
        print_info = i % save_strategy.n_info == 0
        write_walker_every_n(liveset.walkers[1], i, save_strategy)
        if observables !== nothing || dead_point_callback !== nothing
            # Pre-sort with the step's own comparator and hold the walker the
            # step will cull: the step re-sorts (stable sort, so the identity
            # permutation here) and culls walkers[1] on accept. `popfirst!`
            # removes but never mutates the culled walker, so evaluating the
            # callbacks on it after the step is exact.
            sort_by_energy!(liveset)
            culled = liveset.walkers[1]
        end
        # The live count the step culls from (the count its charge uses); recorded
        # beside log_compression so that a ledger converts between the compression
        # conventions exactly, tie blocks and short refills included
        n_live_row = length(liveset.walkers)
        step_ret = nested_sampling_step!(liveset, ns_params, mc_routine; ns_iteration=i)
        iter, emax, liveset, ns_params = step_ret[1], step_ret[2], step_ret[3], step_ret[4]
        # Serial atomistic steps additionally return the per-cull log-compression
        # (plateau-aware culling); other step methods keep the four-value return
        # and their ledgers gain no column.
        log_t = length(step_ret) >= 5 ? step_ret[5] : missing
        @debug "n_step $i, iter: $iter, emax: $emax"
        if ns_params.fail_count >= ns_params.allowed_fail_count
            @warn "Failed to accept MC move $(ns_params.allowed_fail_count) times in a row. Reset step size!"
            ns_params.fail_count = 0
            ns_params.step_size = ns_params.initial_step_size
        end
        if !(iter isa typeof(missing))
            if culled !== nothing
                emax == culled.energy || error(
                    "NS observable recording: dead-point/observable pairing " *
                    "lost (step culled a walker with energy $emax, but the " *
                    "pre-sorted worst walker had $(culled.energy)); this MC " *
                    "routine is not supported with `observables`/" *
                    "`dead_point_callback`")
            end
            if log_t !== missing && !hasproperty(df, :log_compression)
                # Every accepted row of a log-compression-emitting run carries a
                # value, and the first accepted row is the first push, so the
                # column can be added lazily without backfilling.
                df[!, :log_compression] = Float64[]
                df[!, :n_live] = Int[]
            end
            if record_move_rates
                # Snapshot-differenced per-iteration deltas plus the adapted
                # step size at row push; plateau-eviction rows run no walk and
                # record zeros, failed iterations fold into the next recorded
                # row, and each column sums to its run total
                snap = _move_stats_snapshot(ns_params, can_rate_cols)
                rate_row = (snap .- can_rate_prev..., ns_params.step_size)
                can_rate_prev = snap
                push!(df, observables === nothing ?
                    (iter, emax.val, log_t, n_live_row, rate_row...) :
                    (iter, emax.val, log_t, n_live_row, rate_row...,
                     (Float64(f(culled.configuration)) for (_, f) in observables)...))
            else
                row = observables === nothing ? (iter, emax.val) :
                    (iter, emax.val,
                     (Float64(f(culled.configuration)) for (_, f) in observables)...)
                push!(df, log_t === missing ? row : (row..., log_t, n_live_row))
            end
            dead_point_callback === nothing || dead_point_callback(iter, culled)
        end
        print_message(i, iter, emax, ns_params.step_size, print_info, liveset)
        write_df_every_n(df, i, save_strategy)
        write_ls_every_n(liveset, i, save_strategy)
    end
    return df, liveset, ns_params
end

function print_message(i, iter, emax, step_size, print_info, liveset::LatticeWalkers)
    if print_info && !(iter isa typeof(missing))
        @info "iter: $(liveset.walkers[1].iter), emax: $(emax)"
    elseif print_info && iter isa typeof(missing)
        @info "MC move failed, step: $(i), emax: $(liveset.walkers[1].energy)"
    end
end

function print_message(i, iter, emax, step_size, print_info, liveset::AtomWalkers)
    if print_info && !(iter isa typeof(missing))
        @info "iter: $(liveset.walkers[1].iter), emax: $(emax.val), step_size: $(round(step_size; sigdigits=4))"
    elseif print_info && iter isa typeof(missing)
        @info "MC move failed, step: $(i), emax: $(liveset.walkers[1].energy.val), step_size: $(round(step_size; sigdigits=4))"
    end
end


# ======================================================================
# Grand-canonical nested sampling
# ======================================================================

"""
    _grand_potential(walker::LatticeWalker{1}, mu::Float64) -> typeof(0.0u"eV")

Compute Ω = E − μN for a single-component lattice walker.
"""
function _grand_potential(walker::LatticeWalker{1}, mu::Float64)
    n = sum(walker.configuration.components[1])
    return walker.energy - mu * n * unit(walker.energy)
end

"""
    _clone_walker_shared_geometry(w::LatticeWalker)

Clone an `MLattice` walker for a replacement walk, copying only its occupancy
vectors, energy, and iteration counter while sharing the run-invariant
geometry by reference (the `Val(:share_geometry)` constructor). The
geometry fields are never mutated after construction and the lattice
drivers are serial loops, so the clone is behaviorally identical to a
`deepcopy`: it draws no randomness and changes no floating-point value.

For an `AtomicLattice`, the clone uses `deepcopy` so each walker has its own ASE frame.
"""
_clone_walker_shared_geometry(w::LatticeWalker) =
    _shared_geometry_walker(w, w.configuration)

function _shared_geometry_walker(w::LatticeWalker, cfg::MLattice{C,G}) where {C,G}
    shared = MLattice{C,G}(Val(:share_geometry), cfg,
                           [copy(v) for v in cfg.components])
    return LatticeWalker(shared, energy=w.energy, iter=w.iter)
end

_shared_geometry_walker(w::LatticeWalker, cfg::AtomicLattice) = deepcopy(w)

"""
    _keep_unmoved_clone!(walker::LatticeWalker, h, ceiling::Float64, delta::Float64; mu::Float64=0.0) -> Bool

Keep a replacement whose decorrelation walk accepted no move. The clone still
holds its parent's arrangement, which lies below the ceiling, so it is a
sample of the prior restricted below the ceiling like any walked clone; only
its tie-breaking offset is redrawn, from the offset's law given the
arrangement: uniform on `[-delta/2, min(delta/2, ceiling - (U - mu*N)))`, with
`U` the unperturbed energy (`mu = 0` for the energy-sorted samplers). As in
the lattice walks, `ceiling`, `mu`, `U` and the stored energy are in the
walker's energy unit, whatever the Hamiltonian's unit. The walker's energy
becomes `U` plus the new offset.

Returns `false` and leaves the walker unchanged when no offset puts the
arrangement strictly below the ceiling in floating point: with `delta = 0`,
an arrangement tied with the ceiling; with `delta > 0`, a level whose offset
range the ceiling has used up to floating-point resolution (after a long run
of culls within one level). The step then records nothing, as before.

Discarding an unmoved clone and retrying from another parent would select
new walkers by their parents' ability to move: walkers whose walks often fail
(an empty lattice under a small reference fugacity, compact arrangements
under a low ceiling) would be copied too rarely, biasing the estimated prior
masses. Draws one `rand()` when `delta > 0` and the offset range reaches
below the ceiling, none otherwise.
"""
function _keep_unmoved_clone!(walker::LatticeWalker, h, ceiling::Float64,
                              delta::Float64; mu::Float64=0.0)
    eu = unit(walker.energy)
    raw = ustrip(eu, interacting_energy(walker.configuration, h))
    n = sum(walker.configuration.components[1])
    e = raw
    if delta > 0.0
        hi = min(delta / 2, ceiling - (raw - mu * n))
        hi > -delta / 2 || return false
        e = raw + (-delta / 2 + rand() * (hi + delta / 2))
    end
    # the rounded key, as the walks compare it: a proposal at the ceiling is rejected
    e - mu * n < ceiling || return false
    walker.energy = e * eu
    return true
end

"""
    _perturbation_energy_bound(h, lattice) -> Union{Float64,Nothing}

Magnitude bound on the lattice energy in the Hamiltonian's own energy
units: the on-site magnitude times the site count, plus each coupled
shell's magnitude times its total ordered-entry count over two (image
multiplicity included, read from the built neighbor lists), plus the
site-field and cluster magnitudes where applicable. Returns `nothing` for
Hamiltonian types without a method, which skips the tie-breaker warning.
"""
function _perturbation_energy_bound(h::GenericLatticeHamiltonian{N,U},
                                    lattice) where {N,U}
    nbrs = lattice.neighbors
    b = abs(ustrip(h.on_site_interaction)) * length(lattice.components[1])
    shells = isempty(nbrs) ? 0 : length(nbrs[1])
    for n in 1:min(N, shells)
        entries = sum(length(nbrs[i][n]) for i in eachindex(nbrs))
        b += abs(ustrip(h.nth_neighbor_interactions[n])) * entries / 2
    end
    return b
end
function _perturbation_energy_bound(h::GenericLatticeHamiltonian{0}, lattice::AtomicLattice)
    return abs(Float64(ustrip(h.on_site_interaction))) * num_sites(lattice)
end
function _perturbation_energy_bound(h::SiteFieldLatticeHamiltonian, lattice)
    b = _perturbation_energy_bound(h.base, lattice)
    b === nothing && return nothing
    return b + sum(x -> abs(ustrip(x)), h.field)
end
_perturbation_energy_bound(h::MLatticeHamiltonian, lattice) =
    _perturbation_energy_bound(h.Hamiltonians[1, 1], lattice)
function _perturbation_energy_bound(h::ClusterLatticeHamiltonian, lattice)
    b = _perturbation_energy_bound(h.pair_ham, lattice)
    b === nothing && return nothing
    for c in h.clusters
        b += abs(ustrip(c.coupling)) * length(c.embeddings)
    end
    return b
end
_perturbation_energy_bound(h, lattice) = nothing

"""
    _warn_perturbation_scale(liveset::LatticeGasWalkers, delta::Float64)

Warn once, at driver entry, when the configured `energy_perturbation` sits
below the documented degenerate-plateau resolution floor
`K^2 * eps(E_bound)`: below it the K walkers cannot reliably draw
distinct tie-breaking values on a degenerate plateau, and the failure mode
is silent (plateaus decompress at machine granularity and read as poor
mixing). A warning, never a throw; a zero perturbation is a deliberate
no-perturbation choice and is not warned about.
"""
function _warn_perturbation_scale(liveset::LatticeGasWalkers, delta::Float64)
    isempty(liveset.walkers) && return nothing
    bound = _perturbation_energy_bound(liveset.hamiltonian,
                                       liveset.walkers[1].configuration)
    bound === nothing && return nothing
    floor_delta = length(liveset.walkers)^2 * eps(bound)
    if 0.0 < delta < floor_delta
        @warn "energy_perturbation = $delta sits below the degenerate-" *
              "plateau resolution floor K^2 * eps(E_bound) = $floor_delta " *
              "(E_bound = $bound in the Hamiltonian's energy units, K = " *
              "$(length(liveset.walkers))); ties may decompress at machine " *
              "granularity and read as poor mixing. Recommended minimum: " *
              "$floor_delta."
    end
    return nothing
end

function _check_atomic_gc_components(liveset::LatticeGasWalkers)
    # Both GC drivers randomize the input walkers in place before the first step.
    if any(w -> w.configuration isa AtomicLattice &&
                !(w.configuration isa AtomicLattice{1}), liveset.walkers)
        throw(ArgumentError("grand-canonical lattice sampling requires a single-component AtomicLattice"))
    end
    return nothing
end

"""
    _init_gc_walkers!(liveset::LatticeGasWalkers, gc_params::GrandCanonicalNestedSamplingParameters)

Initialize walkers with random microstates for grand-canonical NS.
Each site is occupied independently with probability `gc_params.init_occupation_p`.
"""
function _init_gc_walkers!(liveset::LatticeGasWalkers, gc_params::GrandCanonicalNestedSamplingParameters)
    _check_atomic_gc_components(liveset)
    h = liveset.hamiltonian
    n_max = gc_params.n_max
    for walker in liveset.walkers
        random_microstate!(walker.configuration; p=gc_params.init_occupation_p)
        # Enforce n_max: if too many particles, randomly delete until N ≤ n_max
        n_occ = sum(walker.configuration.components[1])
        if n_occ > n_max
            occupied = findall(walker.configuration.components[1])
            shuffle!(occupied)
            for i in 1:(n_occ - n_max)
                walker.configuration.components[1][occupied[i]] = false
            end
        end
        assign_energy!(walker, h; perturb_energy=gc_params.energy_perturbation)
    end
    return liveset
end

"""
    nested_sampling_step!(liveset::LatticeGasWalkers,
                          gc_params::GrandCanonicalNestedSamplingParameters,
                          mc_routine::MCGrandCanonicalMoves;
                          ns_iteration::Int=0)

Perform one step of grand-canonical nested sampling.

Sorts walkers by Ω = E − μN, removes the worst (highest Ω), clones a parent
with Ω < Ω_worst, and decorrelates the clone via grand-canonical MCMC. A clone
whose walk accepted no move is kept with a redrawn tie-breaking offset (see
`_keep_unmoved_clone!`).

# Returns
- `iter`: Iteration number (or `missing` if no replacement lies strictly
  below the ceiling; see `_keep_unmoved_clone!`).
- `omega_max`: The Ω value of the removed walker (with units).
- `energy`: The E value of the removed walker.
- `num_particles`: The N value of the removed walker.
- `liveset`: The updated liveset.
- `gc_params`: The updated parameters.
"""
function nested_sampling_step!(liveset::LatticeGasWalkers,
                               gc_params::GrandCanonicalNestedSamplingParameters,
                               mc_routine::MCGrandCanonicalMoves;
                               ns_iteration::Int=0)
    ats = liveset.walkers
    h = liveset.hamiltonian
    mu = gc_params.chemical_potential
    n_walkers = length(ats)

    # Sort by grand potential (descending — worst first): one O(K·M) key
    # sweep, then a stable sortperm on the cached keys. The comparisons see
    # the identical key values, so the resulting order (ties included), the
    # random stream, and every recorded digit match the by-comparator sort,
    # while the per-iteration cost drops from O(K·M·log K) to
    # O(K·M + K·log K); the cached keys are reused below.
    omega_keys = [_grand_potential(w, mu) for w in ats]
    omega_perm = sortperm(omega_keys, rev=true)
    permute!(ats, omega_perm)
    permute!(omega_keys, omega_perm)

    iter::Union{Missing,Int} = missing
    worst = ats[1]
    omega_worst = omega_keys[1]
    energy_worst = worst.energy
    n_worst = sum(worst.configuration.components[1])

    # Select parent: prefer walkers strictly below omega_worst
    omega_max_val = omega_worst.val  # unitless for the MC function
    eligible = [k for k in 2:n_walkers if omega_keys[k] < omega_worst]
    if !isempty(eligible)
        parent_idx = rand(eligible)
    else
        parent_idx = rand(2:n_walkers)
    end
    to_walk = _clone_walker_shared_geometry(ats[parent_idx])

    # Decorrelate via GC MCMC
    accept, rate, to_walk, cl_accepted, cl_total, move_stats = MC_grand_canonical_walk!(
        gc_params.mc_steps, to_walk, h, omega_max_val, mu;
        p_move=mc_routine.p_move, p_insert=mc_routine.p_insert,
        energy_perturb=gc_params.energy_perturbation,
        n_max=gc_params.n_max,
        clusters_freq=mc_routine.clusters_freq,
        swaps_freq=mc_routine.swaps_freq,
        cluster_p=gc_params.cluster_p,
        p_bias=mc_routine.p_bias,
        bias_predicate=mc_routine.bias_predicate,
        bias_shells=mc_routine.bias_shells,
        incremental=mc_routine.incremental,
        swap_mode=mc_routine.swap_mode,
        perturbation_mode=mc_routine.perturbation_mode)

    # A walk that accepted no move keeps its unmoved clone with a redrawn
    # tie-breaking offset below the Ω ceiling (`_keep_unmoved_clone!`);
    # `fail_count` still counts consecutive walks that accepted no move
    moved = accept
    accept = accept || _keep_unmoved_clone!(to_walk, h, omega_max_val,
                                            gc_params.energy_perturbation; mu=mu)
    if accept
        push!(ats, to_walk)
        popfirst!(ats)
        update_iter!(liveset)
        gc_params.fail_count = moved ? 0 : gc_params.fail_count + 1
        iter = liveset.walkers[1].iter
    else
        omega_worst = missing
        energy_worst = missing
        n_worst = missing
        gc_params.fail_count += 1
    end

    # Accumulate cluster acceptance stats and adapt cluster_p
    _accumulate_cluster_stats!(gc_params, mc_routine, cl_accepted, cl_total, ns_iteration)
    _accumulate_move_stats!(gc_params, move_stats)

    return iter, omega_worst, energy_worst, n_worst, liveset, gc_params
end

"""
    grand_canonical_nested_sampling(liveset::LatticeGasWalkers,
                                    gc_params::GrandCanonicalNestedSamplingParameters,
                                    n_steps::Int64,
                                    mc_routine::MCGrandCanonicalMoves,
                                    save_strategy::DataSavingStrategy)

Run the grand-canonical nested sampling loop.
An `AtomicLattice` must have a single component.

Initializes walkers with random microstates, then iterates: remove the
highest-Ω walker, record (Ω, E, N), replace with a decorrelated clone.

# Arguments
- `liveset::LatticeGasWalkers`: The initial liveset (walkers will be re-initialized).
- `gc_params::GrandCanonicalNestedSamplingParameters`: GC-NS parameters including μ.
- `n_steps::Int64`: Number of NS iterations.
- `mc_routine::MCGrandCanonicalMoves`: The GC move routine.
- `save_strategy::DataSavingStrategy`: Strategy for periodic output.
- `observables`: Optional vector of `name::Symbol => callback` pairs
  recording per-dead-point observables as extra ledger columns; see
  [`nested_sampling`](@ref).
- `dead_point_callback`: Optional per-dead-point callback
  `(iter, walker) -> ...` invoked with the culled walker immediately after
  its ledger row is pushed; see [`nested_sampling`](@ref) for the contract.

- `stop_on_stall::Bool=false`: When true and `fail_count` reaches
  `allowed_fail_count`, warn once and return the partial ledger and the
  intact live set (`fail_count` stays at threshold); the ledger includes the
  row of the step that reached the threshold when that step kept its unmoved
  clone. The default keeps the shipped warn-and-continue behavior
  byte-identically.
- `record_move_rates::Bool=false`: When true the ledger gains the twelve
  per-iteration lattice acceptance columns (kernel key order,
  `_LATTICE_MOVE_RATE_COLUMNS`), snapshot-differenced from the run totals;
  a step that kept its unmoved clone records its rejected attempts in its
  own row, and a step that records no row (no replacement strictly below the
  ceiling; see `_keep_unmoved_clone!`) folds into the next recorded row. The
  default keeps the shipped schema.

# Returns
- `df::DataFrame`: Columns `[:iter, :omega, :energy, :num_particles]`,
  plus one column per requested observable.
- `liveset::LatticeGasWalkers`: The final liveset (surviving walkers).
- `gc_params::GrandCanonicalNestedSamplingParameters`: Updated parameters.
"""
function grand_canonical_nested_sampling(liveset::LatticeGasWalkers,
                                         gc_params::GrandCanonicalNestedSamplingParameters,
                                         n_steps::Int64,
                                         mc_routine::MCGrandCanonicalMoves,
                                         save_strategy::DataSavingStrategy;
                                         observables::Union{Nothing,AbstractVector{<:Pair{Symbol,<:Any}}}=nothing,
                                         dead_point_callback::Union{Nothing,Function}=nothing,
                                         stop_on_stall::Bool=false,
                                         record_move_rates::Bool=false)
    # Initialize walkers with random microstates
    _init_gc_walkers!(liveset, gc_params)
    _warn_perturbation_scale(liveset, gc_params.energy_perturbation)

    # Initialize cluster_p and reset counters from MCGrandCanonicalMoves if applicable
    if mc_routine.clusters_freq > 0
        gc_params.cluster_p = mc_routine.initial_cluster_p
        gc_params.cluster_accepted = 0.0
        gc_params.cluster_total = 0.0
        empty!(gc_params.cluster_p_history)
        empty!(gc_params.cluster_accept_history)
        empty!(gc_params.cluster_adjust_iterations)
    end
    # Run-total per-move-type counters: always reset, independent of the
    # cluster-move configuration above
    empty!(gc_params.move_stats)

    df = DataFrame(iter=Int[], omega=Float64[], energy=Float64[], num_particles=Int[])
    if record_move_rates
        for name in _LATTICE_MOVE_RATE_COLUMNS
            df[!, name] = Int[]
        end
    end
    if observables !== nothing
        _validate_observables(observables, liveset)
        for (name, _) in observables
            df[!, name] = Float64[]
        end
    end
    culled = nothing
    lat_rate_prev = record_move_rates ?
        _move_stats_snapshot(gc_params, _LATTICE_MOVE_RATE_COLUMNS) : nothing

    for i in 1:n_steps
        print_info = i % save_strategy.n_info == 0
        write_walker_every_n(liveset.walkers[1], i, save_strategy)

        if observables !== nothing || dead_point_callback !== nothing
            # Pre-sort with the step's own ordering (Ω = E − μN, descending,
            # cached keys through a stable sortperm, order-identical to the
            # by-comparator sort) and hold the walker the step will cull;
            # see `nested_sampling`.
            pre_keys = [_grand_potential(w, gc_params.chemical_potential)
                        for w in liveset.walkers]
            permute!(liveset.walkers, sortperm(pre_keys, rev=true))
            culled = liveset.walkers[1]
        end

        iter, omega, energy, n_par, liveset, gc_params = nested_sampling_step!(
            liveset, gc_params, mc_routine; ns_iteration=i)

        @debug "GC-NS step $i, iter: $iter, omega: $omega, energy: $energy, N: $n_par"

        # The stall stop follows the ledger push below: a step whose walk
        # accepted no move may still have culled (it kept its unmoved clone)
        stalled = gc_params.fail_count >= gc_params.allowed_fail_count
        if stalled
            @warn "GC-NS: Failed $(gc_params.allowed_fail_count) times in a row."
        end

        if !(iter isa typeof(missing))
            if culled !== nothing
                omega == _grand_potential(culled, gc_params.chemical_potential) || error(
                    "GC-NS observable recording: dead-point/observable " *
                    "pairing lost (step culled a walker with Ω = $omega, but " *
                    "the pre-sorted worst walker had Ω = " *
                    "$(_grand_potential(culled, gc_params.chemical_potential)))")
            end
            if record_move_rates
                # Snapshot-differenced per-iteration deltas: failed
                # iterations fold into the next recorded row, so each column
                # sums to the run totals accumulated through the last
                # recorded row (the atomistic convention; trailing failed
                # iterations after the last recorded row are unledgered)
                snap = _move_stats_snapshot(gc_params, _LATTICE_MOVE_RATE_COLUMNS)
                lat_rate_row = snap .- lat_rate_prev
                lat_rate_prev = snap
            else
                lat_rate_row = ()
            end
            if observables === nothing
                push!(df, (iter, omega.val, energy.val, n_par, lat_rate_row...))
            else
                push!(df, (iter, omega.val, energy.val, n_par, lat_rate_row...,
                           (Float64(f(culled.configuration)) for (_, f) in observables)...))
            end
            dead_point_callback === nothing || dead_point_callback(iter, culled)
        end

        if print_info && !(iter isa typeof(missing))
            @info "GC-NS iter: $(iter), Ω: $(omega), E: $(energy), N: $(n_par)"
        elseif print_info && iter isa typeof(missing)
            @info "GC-NS MC move failed, step: $(i)"
        end

        if stalled
            # Opt-in stall stop: return the partial ledger and the intact
            # live set instead of burning the remaining iteration budget
            # (the driver re-initializes its live set on entry, so a stalled
            # run cannot be chunked around from outside). The break leaves
            # fail_count at threshold so a caller can distinguish a stalled
            # return (the atomistic convention).
            stop_on_stall && break
            gc_params.fail_count = 0
        end

        write_df_every_n(df, i, save_strategy)
        write_ls_every_n(liveset, i, save_strategy)
    end

    return df, liveset, gc_params
end

# ======================================================================
# Ideal-gas-referenced grand-canonical nested sampling
# ======================================================================

"""
    mutable struct IdealGasReferencedGCNSParameters <: SamplingParameters

Parameters for ideal-gas-referenced grand-canonical nested sampling on
lattice systems.

The prior is the non-interacting (ideal) lattice gas at reference fugacity
`z0`: a Bernoulli product measure in which each site is occupied independently
with probability `p0 = z0/(1 + z0)`, so a configuration with N particles
carries prior weight `z0^N` and the total prior mass on M sites is
`(1 + z0)^M`. Nested sampling culls on the energy E alone — the chemical
potential does not enter the sampler. Both μ and T are recovered in
post-processing (see `gc_thermodynamic_stats_ideal_ref` in `AnalysisTools`),
so a single run yields Ξ(μ, T) over a continuous temperature range and a
neighborhood of μ around `μ_ref(T) = k_B T ln z0`.

Setting `reference_fugacity = 1` makes the prior the uniform measure over all
2^M microstates — the same prior as the Ω-sorted construction in
`GrandCanonicalNestedSamplingParameters`, which instead bakes a single μ into
the sort quantity Ω = E − μN.

Unlike the Ω-sorted construction there is deliberately no `n_max` field: the
post-processing normalization `(1 + z0)^M` is the prior mass of the *full*
occupation range N ∈ {0, …, M}, and capping insertions would silently
truncate the prior support and bias Ξ.

# Fields
- `mc_steps::Int64`: MCMC steps per replacement walker.
- `reference_fugacity::Float64`: Reference fugacity z0 of the ideal-lattice-gas prior.
- `energy_perturbation::Float64`: Perturbation to break energy degeneracies.
  Required to be nonzero on lattices (degenerate levels stall the strict `<`
  ceiling and bias the evidence — enforced by the keyword constructor); must
  remain ≪ k_B·T at the lowest temperature targeted in post-processing, since
  perturbed energies are recorded. It must also stay *above* the float
  resolution of the largest energies on the ladder — keep
  `energy_perturbation / eps(E_max)` above ~`K²` so the `K` walkers draw
  distinct tie-breaking values on a degenerate plateau. The default `1e-12`
  satisfies that only for `E_max` up to `O(1) eV`; finite-J hard-core ladders
  reach `E_max = J·M·c/2`, so use `1e-9` there (safe through
  `E_max ≈ 10³ eV`, i.e. a few hundred sites at `J = 1 eV`) and scale it
  proportionally beyond — see the hard-core recipe in the
  `GenericLatticeHamiltonian` docstring.
- `random_seed::Int64`: Kept for parity with `GrandCanonicalNestedSamplingParameters`;
  **not currently consumed** by the NS loop — call `Random.seed!` before
  `ideal_gas_referenced_nested_sampling` for reproducible runs.
- `fail_count::Int64`: Consecutive steps whose walk accepted no move (their
  unmoved clones are kept when an offset puts them below the ceiling).
- `allowed_fail_count::Int64`: Maximum consecutive failures before warning.
- `cluster_p::Float64`: Current cluster growth probability (mutable runtime state).
- `cluster_accepted::Float64`: Accepted cluster moves in current adjustment window.
- `cluster_total::Float64`: Total cluster moves attempted in current adjustment window.
- `cluster_p_history::Vector{Float64}`: Trajectory of cluster_p after each adjustment.
- `cluster_accept_history::Vector{Float64}`: Acceptance rate at each adjustment.
- `cluster_adjust_iterations::Vector{Int}`: NS iteration index at each adjustment.
- `move_stats::Dict{Symbol,Int}`: Run-total per-move-type attempt/accept counters
  accumulated from every decorrelation walk (keys match the walk's `move_stats`
  NamedTuple; cleared once at run start, never window-reset).
"""
mutable struct IdealGasReferencedGCNSParameters <: SamplingParameters
    mc_steps::Int64
    reference_fugacity::Float64
    energy_perturbation::Float64
    random_seed::Int64
    fail_count::Int64
    allowed_fail_count::Int64
    cluster_p::Float64
    cluster_accepted::Float64
    cluster_total::Float64
    cluster_p_history::Vector{Float64}
    cluster_accept_history::Vector{Float64}
    cluster_adjust_iterations::Vector{Int}
    move_stats::Dict{Symbol,Int}
end

"""
    IdealGasReferencedGCNSParameters(;
        mc_steps=100, reference_fugacity=1.0, energy_perturbation=1e-12,
        random_seed=1234, fail_count=0, allowed_fail_count=10,
        cluster_p=0.3, cluster_accepted=0.0, cluster_total=0.0,
        cluster_p_history=Float64[], cluster_accept_history=Float64[],
        cluster_adjust_iterations=Int[], move_stats=Dict{Symbol,Int}())

Convenience constructor for `IdealGasReferencedGCNSParameters`.

`reference_fugacity` (z0) must be positive. Choose z0 near the target
fugacity range `exp(βμ)` of interest: post-run reweighting to a target (μ, T)
carries a factor `(exp(βμ)/z0)^N` per sample, and its effective sample size
degrades as `|βμ − ln z0|` grows (roughly beyond `1/√Var(N)`).

The `cluster_*` fields are mutable runtime state for adaptive cluster move
tuning, initialized from the static configuration on `MCGrandCanonicalMoves`
at the start of `ideal_gas_referenced_nested_sampling` when `clusters_freq > 0`.

`move_stats` holds run-total per-move-type attempt/accept counters accumulated
from every decorrelation walk (keys match the walk's `move_stats` NamedTuple;
never window-reset, cleared once at the start of each run).
"""
function IdealGasReferencedGCNSParameters(;
    mc_steps::Int64=100,
    reference_fugacity::Float64=1.0,
    energy_perturbation::Float64=1e-12,
    random_seed::Int64=1234,
    fail_count::Int64=0,
    allowed_fail_count::Int64=10,
    cluster_p::Float64=0.3,
    cluster_accepted::Float64=0.0,
    cluster_total::Float64=0.0,
    cluster_p_history::Vector{Float64}=Float64[],
    cluster_accept_history::Vector{Float64}=Float64[],
    cluster_adjust_iterations::Vector{Int}=Int[],
    move_stats::Dict{Symbol,Int}=Dict{Symbol,Int}(),
)
    if reference_fugacity <= 0.0
        throw(ArgumentError("reference_fugacity must be positive"))
    end
    if energy_perturbation == 0.0
        throw(ArgumentError("energy_perturbation must be nonzero: degenerate " *
            "lattice energy levels stall the strict < ceiling and bias the evidence"))
    end
    IdealGasReferencedGCNSParameters(
        mc_steps, reference_fugacity, energy_perturbation,
        random_seed, fail_count, allowed_fail_count,
        cluster_p, cluster_accepted, cluster_total,
        cluster_p_history, cluster_accept_history, cluster_adjust_iterations,
        move_stats,
    )
end

"""
    _init_ideal_gas_ref_walkers!(liveset::LatticeGasWalkers,
                                 params::IdealGasReferencedGCNSParameters)

Initialize walkers as exact i.i.d. draws from the ideal-lattice-gas prior:
each site occupied independently with probability `z0/(1 + z0)`.
"""
function _init_ideal_gas_ref_walkers!(liveset::LatticeGasWalkers,
                                      params::IdealGasReferencedGCNSParameters)
    _check_atomic_gc_components(liveset)
    h = liveset.hamiltonian
    z0 = params.reference_fugacity
    p0 = z0 / (1.0 + z0)
    for walker in liveset.walkers
        random_microstate!(walker.configuration; p=p0)
        assign_energy!(walker, h; perturb_energy=params.energy_perturbation)
        # Reset the iteration counter: df.iter feeds the ωᵢ prior-volume
        # weights, so a stale counter from a reused liveset corrupts them
        walker.iter = 0
    end
    return liveset
end

"""
    nested_sampling_step!(liveset::LatticeGasWalkers,
                          params::IdealGasReferencedGCNSParameters,
                          mc_routine::MCGrandCanonicalMoves;
                          ns_iteration::Int=0)

Perform one step of ideal-gas-referenced grand-canonical nested sampling.

Sorts walkers by energy E (not Ω — the chemical potential plays no role in
the sampler), removes the worst (highest E), clones a parent with E < E_worst,
and decorrelates the clone via grand-canonical MCMC that preserves the
`z0^N`-weighted prior below the energy ceiling. A clone whose walk accepted no
move is kept with a redrawn tie-breaking offset (see `_keep_unmoved_clone!`).

# Returns
- `iter`: Iteration number (or `missing` if no replacement lies strictly
  below the ceiling; see `_keep_unmoved_clone!`).
- `emax`: The E value of the removed walker (with units).
- `num_particles`: The N value of the removed walker.
- `liveset`: The updated liveset.
- `params`: The updated parameters.
"""
function nested_sampling_step!(liveset::LatticeGasWalkers,
                               params::IdealGasReferencedGCNSParameters,
                               mc_routine::MCGrandCanonicalMoves;
                               ns_iteration::Int=0)
    ats = liveset.walkers
    h = liveset.hamiltonian
    n_walkers = length(ats)

    # Sort by energy (descending — worst first); the z0^N prior weighting is
    # maintained by the MC walk, not by the sort
    sort_by_energy!(liveset)

    iter::Union{Missing,Int} = missing
    worst = ats[1]
    emax_worst = worst.energy
    n_worst = sum(worst.configuration.components[1])

    emax_val = emax_worst.val  # unitless for the MC function
    eligible = [k for k in 2:n_walkers if ats[k].energy < emax_worst]
    if !isempty(eligible)
        parent_idx = rand(eligible)
    else
        parent_idx = rand(2:n_walkers)
    end
    to_walk = _clone_walker_shared_geometry(ats[parent_idx])

    # Decorrelate via GC MCMC: with mu = 0 the Ω ceiling reduces to an energy
    # ceiling, and z0 weights the insert/delete acceptance to preserve the
    # Bernoulli(z0/(1+z0)) prior
    accept, rate, to_walk, cl_accepted, cl_total, move_stats = MC_grand_canonical_walk!(
        params.mc_steps, to_walk, h, emax_val, 0.0;
        p_move=mc_routine.p_move, p_insert=mc_routine.p_insert,
        energy_perturb=params.energy_perturbation,
        z0=params.reference_fugacity,
        clusters_freq=mc_routine.clusters_freq,
        swaps_freq=mc_routine.swaps_freq,
        cluster_p=params.cluster_p,
        p_bias=mc_routine.p_bias,
        bias_predicate=mc_routine.bias_predicate,
        bias_shells=mc_routine.bias_shells,
        incremental=mc_routine.incremental,
        swap_mode=mc_routine.swap_mode,
        perturbation_mode=mc_routine.perturbation_mode)

    # A walk that accepted no move keeps its unmoved clone with a redrawn
    # tie-breaking offset below the energy ceiling (`_keep_unmoved_clone!`);
    # `fail_count` still counts consecutive walks that accepted no move
    moved = accept
    accept = accept || _keep_unmoved_clone!(to_walk, h, emax_val, params.energy_perturbation)
    if accept
        push!(ats, to_walk)
        popfirst!(ats)
        update_iter!(liveset)
        params.fail_count = moved ? 0 : params.fail_count + 1
        iter = liveset.walkers[1].iter
    else
        emax_worst = missing
        n_worst = missing
        params.fail_count += 1
    end

    # Accumulate cluster acceptance stats and adapt cluster_p
    _accumulate_cluster_stats!(params, mc_routine, cl_accepted, cl_total, ns_iteration)
    _accumulate_move_stats!(params, move_stats)

    return iter, emax_worst, n_worst, liveset, params
end

"""
    ideal_gas_referenced_nested_sampling(liveset::LatticeGasWalkers,
                                         params::IdealGasReferencedGCNSParameters,
                                         n_steps::Int64,
                                         mc_routine::MCGrandCanonicalMoves,
                                         save_strategy::DataSavingStrategy)

Run the ideal-gas-referenced grand-canonical nested sampling loop.
An `AtomicLattice` must have a single component.

Walkers are initialized as exact i.i.d. draws from the ideal-lattice-gas
prior at reference fugacity z0 (each site occupied with probability
`z0/(1 + z0)`), then the loop iterates: remove the highest-energy walker,
record (E, N), replace with a clone decorrelated below the energy ceiling
under the `z0^N`-weighted prior. The chemical potential never enters the
run; a single run is post-processed to Ξ(μ, T) on an arbitrary (μ, T) grid
by `gc_thermodynamic_stats_ideal_ref` in `AnalysisTools`, which also needs
the surviving live walkers' (E, N) for the live-set tail closure —
extract them from the returned liveset.

# Arguments
- `liveset::LatticeGasWalkers`: The initial liveset (walkers will be re-initialized).
- `params::IdealGasReferencedGCNSParameters`: Parameters including the reference fugacity z0.
- `n_steps::Int64`: Number of NS iterations.
- `mc_routine::MCGrandCanonicalMoves`: The GC move routine (reused from the Ω-sorted construction).
- `save_strategy::DataSavingStrategy`: Strategy for periodic output.
- `observables`: Optional vector of `name::Symbol => callback` pairs
  recording per-dead-point observables (e.g. `order_parameter_c2x2`) as
  extra ledger columns; see [`nested_sampling`](@ref). The recorded columns
  feed the `observable_cols` machinery of
  `gc_thermodynamic_stats_ideal_ref`.
- `dead_point_callback`: Optional per-dead-point callback
  `(iter, walker) -> ...` invoked with the culled walker immediately after
  its ledger row is pushed; see [`nested_sampling`](@ref) for the contract.
  Configurations collected here support post-run re-evaluation under a
  second Hamiltonian, whose energies substitute for the `emax` column (and
  the live tail) in `gc_thermodynamic_stats_ideal_ref`: the prior-volume
  weights depend only on the iteration index, so the substituted column is
  a valid estimator of the second Hamiltonian's grand potential over the
  same ladder, with the returned Kish N_eff as its fidelity diagnostic.

- `stop_on_stall::Bool=false`: When true and `fail_count` reaches
  `allowed_fail_count`, warn once and return the partial ledger and the
  intact live set (`fail_count` stays at threshold); the ledger includes the
  row of the step that reached the threshold when that step kept its unmoved
  clone. The default keeps the shipped warn-and-continue behavior
  byte-identically.
- `record_move_rates::Bool=false`: When true the ledger gains the twelve
  per-iteration lattice acceptance columns (kernel key order,
  `_LATTICE_MOVE_RATE_COLUMNS`), snapshot-differenced from the run totals;
  a step that kept its unmoved clone records its rejected attempts in its
  own row, and a step that records no row (no replacement strictly below the
  ceiling; see `_keep_unmoved_clone!`) folds into the next recorded row. The
  default keeps the shipped schema.

# Returns
- `df::DataFrame`: Columns `[:iter, :emax, :num_particles]`,
  plus one column per requested observable.
- `liveset::LatticeGasWalkers`: The final liveset (surviving walkers).
- `params::IdealGasReferencedGCNSParameters`: Updated parameters.
"""
function ideal_gas_referenced_nested_sampling(liveset::LatticeGasWalkers,
                                              params::IdealGasReferencedGCNSParameters,
                                              n_steps::Int64,
                                              mc_routine::MCGrandCanonicalMoves,
                                              save_strategy::DataSavingStrategy;
                                              observables::Union{Nothing,AbstractVector{<:Pair{Symbol,<:Any}}}=nothing,
                                              dead_point_callback::Union{Nothing,Function}=nothing,
                                              stop_on_stall::Bool=false,
                                              record_move_rates::Bool=false)
    # Initialize walkers as i.i.d. draws from the Bernoulli(z0/(1+z0)) prior
    _init_ideal_gas_ref_walkers!(liveset, params)
    _warn_perturbation_scale(liveset, params.energy_perturbation)

    # Initialize cluster_p and reset counters from MCGrandCanonicalMoves if applicable
    if mc_routine.clusters_freq > 0
        params.cluster_p = mc_routine.initial_cluster_p
        params.cluster_accepted = 0.0
        params.cluster_total = 0.0
        empty!(params.cluster_p_history)
        empty!(params.cluster_accept_history)
        empty!(params.cluster_adjust_iterations)
    end
    # Run-total per-move-type counters: always reset, independent of the
    # cluster-move configuration above
    empty!(params.move_stats)

    df = DataFrame(iter=Int[], emax=Float64[], num_particles=Int[])
    if record_move_rates
        for name in _LATTICE_MOVE_RATE_COLUMNS
            df[!, name] = Int[]
        end
    end
    if observables !== nothing
        _validate_observables(observables, liveset)
        for (name, _) in observables
            df[!, name] = Float64[]
        end
    end
    culled = nothing
    lat_rate_prev = record_move_rates ?
        _move_stats_snapshot(params, _LATTICE_MOVE_RATE_COLUMNS) : nothing

    for i in 1:n_steps
        print_info = i % save_strategy.n_info == 0
        write_walker_every_n(liveset.walkers[1], i, save_strategy)

        if observables !== nothing || dead_point_callback !== nothing
            # Pre-sort with the step's own comparator (energy, descending)
            # and hold the walker the step will cull; see `nested_sampling`.
            sort_by_energy!(liveset)
            culled = liveset.walkers[1]
        end

        iter, emax, n_par, liveset, params = nested_sampling_step!(
            liveset, params, mc_routine; ns_iteration=i)

        @debug "IG-ref GC-NS step $i, iter: $iter, emax: $emax, N: $n_par"

        # The stall stop follows the ledger push below (see
        # grand_canonical_nested_sampling)
        stalled = params.fail_count >= params.allowed_fail_count
        if stalled
            @warn "IG-ref GC-NS: Failed $(params.allowed_fail_count) times in a row."
        end

        if !(iter isa typeof(missing))
            if culled !== nothing
                emax == culled.energy || error(
                    "IG-ref GC-NS observable recording: dead-point/observable " *
                    "pairing lost (step culled a walker with energy $emax, " *
                    "but the pre-sorted worst walker had $(culled.energy))")
            end
            if record_move_rates
                # Snapshot-differenced per-iteration deltas (see the
                # Omega-sorted driver)
                snap = _move_stats_snapshot(params, _LATTICE_MOVE_RATE_COLUMNS)
                lat_rate_row = snap .- lat_rate_prev
                lat_rate_prev = snap
            else
                lat_rate_row = ()
            end
            if observables === nothing
                push!(df, (iter, emax.val, n_par, lat_rate_row...))
            else
                push!(df, (iter, emax.val, n_par, lat_rate_row...,
                           (Float64(f(culled.configuration)) for (_, f) in observables)...))
            end
            dead_point_callback === nothing || dead_point_callback(iter, culled)
        end

        if print_info && !(iter isa typeof(missing))
            @info "IG-ref GC-NS iter: $(iter), E: $(emax), N: $(n_par)"
        elseif print_info && iter isa typeof(missing)
            @info "IG-ref GC-NS MC move failed, step: $(i)"
        end

        if stalled
            # Opt-in stall stop (see grand_canonical_nested_sampling); the
            # break leaves fail_count at threshold
            stop_on_stall && break
            params.fail_count = 0
        end

        write_df_every_n(df, i, save_strategy)
        write_ls_every_n(liveset, i, save_strategy)
    end

    return df, liveset, params
end
"""
    struct MCGalileanWalk <: MCRoutine

Move routine for canonical atomistic nested sampling through the Galilean
reflective walk kernel `MC_galilean_walk!`: all free particles move
collectively along straight lines, reflecting off the constraint boundary
through the energy gradient. Clone semantics (a random survivor is cloned and
decorrelated); three-dimensional only. `ns_params.mc_steps` sets the number of
trajectories per replacement and `ns_params.step_size` the 3N-space segment
length, adapted through the standard step-size machinery on the segment rate.

# Fields
- `n_refresh::Int`: Straight-line segments per trajectory (velocity redrawn
  between trajectories).
"""
struct MCGalileanWalk <: MCRoutine
    n_refresh::Int
    function MCGalileanWalk(; n_refresh::Int=8)
        n_refresh > 0 || throw(ArgumentError("n_refresh must be positive"))
        new(n_refresh)
    end
end

"""
    nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters,
                          mc_routine::MCGalileanWalk; ns_iteration::Int=0)

One canonical nested-sampling step decorrelated by the Galilean reflective walk:
the shape of the serial random-walk step (plateau-aware tie eviction included,
with refill walks running the reflective kernel below the plateau), with the
replacement clone drawn from the survivors and decorrelated through
`MC_galilean_walk!`. A clone whose walk ended no segment inside the constraint is
kept, as in the serial random-walk step (see `_unmoved_clone_below`). Returns the
serial steps' five-value shape, so the driver records `log_compression` and `n_live`
as usual.
"""
function nested_sampling_step!(liveset::AtomWalkers, ns_params::NestedSamplingParameters, mc_routine::MCGalileanWalk; ns_iteration::Int=0)
    sort_by_energy!(liveset)
    ats = liveset.walkers
    pot = liveset.potential
    iter::Union{Missing,Int} = missing
    emax::Union{Missing,typeof(0.0u"eV")} = liveset.walkers[1].energy
    log_t::Union{Missing,Float64} = missing
    n_live = length(ats)
    n_tied = _tie_block_length(ats)
    if (n_tied >= 2 || ns_params.plateau_refill_target != 0) && n_tied < n_live
        if ns_params.plateau_refill_target == 0
            ns_params.plateau_refill_target = n_live
            ns_params.plateau_copy_block = _copy_tie_block(ats, n_tied)
        end
        popfirst!(ats)
        update_iter!(liveset)
        iter = liveset.walkers[1].iter
        log_t = _tie_eviction_log_t(n_live, ns_params)
        if n_tied == 1
            refill_fails = 0
            while length(ats) < ns_params.plateau_refill_target && refill_fails < ns_params.allowed_fail_count
                accept_r, rate_r, at_r = MC_galilean_walk!(ns_params.mc_steps, deepcopy(rand(ats)), pot, emax;
                                                      step_size=ns_params.step_size,
                                                      n_refresh=mc_routine.n_refresh)
                # a clone whose walk accepted no move is kept (`_unmoved_clone_below`)
                if accept_r || _unmoved_clone_below(accept_r, rate_r, at_r.energy, emax)
                    push!(ats, at_r)
                else
                    refill_fails += 1
                end
            end
            length(ats) < ns_params.plateau_refill_target && @warn "Plateau refill left the live set at $(length(ats)) of $(ns_params.plateau_refill_target) walkers after $(refill_fails) failed decorrelation attempts; subsequent culls are charged with the actual live count."
            ns_params.plateau_refill_target = 0
            ns_params.plateau_copy_block = false
        end
        return iter, emax, liveset, ns_params, log_t
    end
    to_walk = deepcopy(rand(ats[2:end]))
    accept, rate, at, gal_stats = MC_galilean_walk!(ns_params.mc_steps, to_walk, pot, emax;
                                         step_size=ns_params.step_size,
                                         n_refresh=mc_routine.n_refresh)
    # Segment counters accumulate on the ordinary path only; refill walks
    # above are deliberately not accumulated (the plateau contract)
    _accumulate_move_stats!(ns_params, gal_stats)
    # A clone whose walk accepted no move is kept (`_unmoved_clone_below`)
    if accept || _unmoved_clone_below(accept, rate, at.energy, emax)
        push!(ats, at)
        popfirst!(ats)
        update_iter!(liveset)
        ns_params.fail_count = accept ? 0 : ns_params.fail_count + 1
        iter = liveset.walkers[1].iter
        log_t = _ordinary_cull_log_t(n_live, ns_params.compression)
    else
        emax = missing
        ns_params.fail_count += 1
    end
    adjust_step_size(ns_params, rate; range=ns_params.accept_range)
    return iter, emax, liveset, ns_params, log_t
end

"""
    struct MCAtomGrandCanonicalMoves <: MCRoutine

Move routine for atomistic ideal-gas-referenced grand-canonical nested sampling:
single-atom displacements mixed with continuous-space insertions and deletions through
the atomistic `MC_grand_canonical_walk!` kernel, optionally cavity-biased through the
kernel's deterministic grid-cell channel (`p_bias`, `bias_radius`, `bias_grid`,
forwarded verbatim; the defaults keep the uniform channel and its random stream
bit-identically). Deliberately lean otherwise: the lattice `MCGrandCanonicalMoves`
carries cluster configuration that has no continuous-space counterpart, and silently
ignored fields on a mismatched routine are a known hazard class.

# Fields
- `p_move::Float64`: Probability of a displacement move.
- `p_insert::Float64`: Probability of an insertion move (deletion takes the remainder).
- `step_rate_source::Symbol`: Which acceptance rate drives the step-size
  adjustment. `:mixed` (the default) keeps the historical behavior, adapting on
  the kernel's combined rate over all three channels; `:move` adapts on the
  displacement-only rate from the walk's per-channel counters, so a collapsing
  insertion or deletion acceptance in a dense interacting system cannot drag the
  displacement step size down against a healthy displacement channel (adjustment
  is skipped when a walk attempted no displacement).
- `mc_steps_per_particle::Float64`: Extra kernel steps per parent particle: a
  decorrelation walk for a parent at particle count N runs
  `mc_steps + round(Int, mc_steps_per_particle * N)` steps, restoring per-sweep
  decorrelation as the count grows. The default 0.0 is draw-count identical to
  the historical fixed-length walk.
"""
struct MCAtomGrandCanonicalMoves <: MCRoutine
    p_move::Float64
    p_insert::Float64
    step_rate_source::Symbol
    mc_steps_per_particle::Float64
    galilean_steps::Int
    galilean_n_refresh::Int
    galilean_step_size::Float64
    p_bias::Float64
    bias_radius::Float64
    bias_grid::Int
    function MCAtomGrandCanonicalMoves(; p_move::Float64=0.5, p_insert::Float64=0.25,
                                       step_rate_source::Symbol=:mixed,
                                       mc_steps_per_particle::Float64=0.0,
                                       galilean_steps::Int=0,
                                       galilean_n_refresh::Int=8,
                                       galilean_step_size::Float64=0.5,
                                       p_bias::Float64=0.0,
                                       bias_radius::Float64=0.0,
                                       bias_grid::Int=0)
        if p_move < 0.0 || p_insert < 0.0 || p_move + p_insert > 1.0
            throw(ArgumentError("p_move and p_insert must satisfy 0 <= p_move + p_insert <= 1"))
        end
        if !(step_rate_source in (:mixed, :move))
            throw(ArgumentError("step_rate_source must be :mixed or :move"))
        end
        if !(mc_steps_per_particle >= 0.0)
            throw(ArgumentError("mc_steps_per_particle must be non-negative"))
        end
        if galilean_steps < 0 || galilean_n_refresh <= 0 || galilean_step_size <= 0.0
            throw(ArgumentError("galilean_steps must be non-negative and galilean_n_refresh, galilean_step_size positive"))
        end
        if p_bias < 0.0 || p_bias > 1.0
            throw(ArgumentError("p_bias must lie in [0, 1]"))
        end
        if p_bias > 0.0 && (bias_radius <= 0.0 || bias_grid < 1)
            throw(ArgumentError("a biased insertion channel (p_bias > 0) requires bias_radius > 0 and bias_grid >= 1"))
        end
        if p_bias == 1.0
            @warn "p_bias = 1: any deletion whose vacated cell is not a post-deletion cavity cell auto-rejects, which can freeze dense states; a mixed channel (p_bias < 1) keeps the chain irreducible." maxlog=1
        end
        new(p_move, p_insert, step_rate_source, mc_steps_per_particle,
            galilean_steps, galilean_n_refresh, galilean_step_size,
            p_bias, bias_radius, bias_grid)
    end
end

# Number of kernel steps for a decorrelation walk whose parent carries n_par
# particles (see `MCAtomGrandCanonicalMoves.mc_steps_per_particle`)
function _gc_walk_length(params::SamplingParameters, mc_routine::MCAtomGrandCanonicalMoves, n_par::Int)
    return params.mc_steps + round(Int, mc_routine.mc_steps_per_particle * n_par)
end

"""
    _grand_potential(walker::AtomWalker{1}, mu::typeof(0.0u"eV")) -> typeof(0.0u"eV")

Compute the ordering scalar Ω = E − μN of an atomistic walker, the continuous
counterpart of the lattice method (`N = walker.list_num_par[1]`). At
`mu = 0.0u"eV"` the product `mu * N` is an exact `+0.0 eV` and the subtraction
returns `walker.energy` bit-for-bit, for every finite energy including `-0.0`.
"""
function _grand_potential(walker::AtomWalker{1}, mu::typeof(0.0u"eV"))
    return walker.energy - mu * walker.list_num_par[1]
end

"""
    _sort_by_grand_potential!(liveset::AtomWalkers, mu::typeof(0.0u"eV"))

Sort the walkers by Ω = E − μN in descending order through the same `sort!` call,
algorithm, and stability as `sort_by_energy!`, so at `mu = 0.0u"eV"` the comparator
values, the resulting order, and the tie order are identical.
"""
function _sort_by_grand_potential!(liveset::AtomWalkers, mu::typeof(0.0u"eV"))
    sort!(liveset.walkers, by = w -> _grand_potential(w, mu), rev=true)
    return liveset
end

"""
    _tie_block_length(walkers, mu::typeof(0.0u"eV"))

Length of the leading block of walkers whose Ω = E − μN equals the first walker's
bit-exactly (the sorted-by-Ω analogue of the one-argument method).
"""
function _tie_block_length(walkers, mu::typeof(0.0u"eV"))
    k1 = _grand_potential(walkers[1], mu)
    n = 1
    while n < length(walkers) && _grand_potential(walkers[n+1], mu) == k1
        n += 1
    end
    return n
end

"""
    mutable struct AtomisticIGRefGCNSParameters <: SamplingParameters

Parameters for atomistic ideal-gas-referenced grand-canonical nested sampling. The
sampler is athermal: the temperature never enters a run, and the chemical potential
enters only through the ordering scalar when `chemical_potential` is nonzero (the
default keeps the energy-sorted construction); both enter the post-run reduction to
Ξ(μ, T), which reweights the recorded (E, N) record to any target.

# Fields
- `mc_steps::Int64`: MCMC steps per replacement walker.
- `reference_activity::typeof(1.0u"Å^-3")`: The reference activity z0 (dimension inverse
  volume). The driver folds the dimensionless z0V once from the walkers' shared
  orthorhombic cell.
- `species::Symbol`: Chemical identity of inserted particles, passed explicitly because
  a walker's configuration may be empty.
- `initial_step_size::Float64`: Initial displacement step size (Angstrom).
- `step_size::Float64`: Current displacement step size (mutable runtime state).
- `step_size_lo::Float64`: Lower bound for the step-size adjustment.
- `step_size_up::Float64`: Upper bound for the step-size adjustment.
- `accept_range::Tuple{Float64,Float64}`: Acceptance-rate window forwarded to the
  step-size adjustment.
- `fail_count::Int64`: Consecutive steps whose replacement walk accepted no move (their
  unmoved clones are kept when below the ceiling), whose clone moved but ended with a
  re-anchored Ω not below the ceiling, or that attempted no walk.
- `allowed_fail_count::Int64`: Maximum consecutive failures before the driver's stall
  contract fires (see `ideal_gas_referenced_nested_sampling`). The default (100,
  matching the canonical atomistic loop) suits interacting descents, where a run of
  failed replacements is an ordinary sampling hiccup rather than a terminal state.
- `plateau_refill_target::Int64`: Live-set size to restore after a plateau eviction
  block (mutable runtime state; reset at driver entry when `initialize=true` and
  carried across `initialize=false` continuations, which own it: a chunked driver
  restores it from its own checkpoint).
- `plateau_copy_block::Bool`: Whether the block in progress was classified, when its first
  walker was evicted, as copies of one configuration (see `_copy_tie_block`; mutable
  runtime state, set and cleared with `plateau_refill_target`, and restored with it by a
  chunked driver).
- `refill_fail_budget::Int64`: Failure budget for one plateau-refill loop. The default
  0 keeps the historical behavior of charging refill failures against
  `allowed_fail_count` cumulatively; a positive value gives each refill loop its own
  budget, so recovering from one difficult plateau block cannot permanently shrink
  the live set within the stall budget. A refill keeps the clone of a walk that accepted
  no move, so a refill attempt fails only when a clone that moved, through its walk or a
  Galilean burst, has a re-anchored Ω not below the plateau.
- `move_stats::Dict{Symbol,Int}`: Run-total per-move-type attempt/accept counters
  accumulated from every ordinary-cull decorrelation walk (cleared once at run
  start; plateau-refill walks are not accumulated).
- `n_max::Int64`: Upper bound on the particle count, for BOUNDED constructions. The
  default `typemax(Int64)` keeps the historical unbounded reference measure
  draw-for-draw (initialization consumes the identical RNG stream and the kernel
  guard never fires). A finite `n_max` defines a different, truncated reference
  measure — the conditional Poisson on `0:n_max` — and is exact for that measure
  only when all three legs move together: initialization draws the truncated law,
  the kernel guard-skips insertions above the cap (a null proposal, Metropolis-
  correct on the truncated measure), and the post-run reduction is normalized by
  the truncated reference mass. A finite `n_max` therefore OBLIGATES passing the
  same `n_max` to `gc_thermodynamic_stats_ideal_ref`; mixing a capped run with the
  unbounded `e^{z0V}` normalization overstates logXi by exactly
  `-log P(Poisson(z0V) <= n_max)` (the surplus reference mass above the cap).
- `chemical_potential::typeof(0.0u"eV")`: Chemical potential of the ORDERING scalar.
  The step sorts, detects plateaus, selects parents, and accepts on
  Ω = E − μN (the grand potential of the lattice grand-canonical construction,
  `GrandCanonicalNestedSamplingParameters`), never through the acceptance ratios or
  the reference measure: insertions and deletions keep the z0-weighted Metropolis
  factors, and the ceiling indicator is evaluated on the proposal's own Ω, so a
  particle-number move faces the per-sector energy ceiling Ω* + μ N_after. The
  default `0.0u"eV"` keeps the energy-sorted construction bit-for-bit: every added
  term is an exact zero addend, no random draw is added or reordered, and the ledger
  schema is unchanged. A nonzero μ orders the descent toward the grand ground state of
  that μ and adds an `:omega` column recording the culled walker's Ω; `:emax` still
  records its energy, so `gc_thermodynamic_stats_ideal_ref` consumes the ledger
  unchanged (its reweighting factor is a function of the recorded (E, N) alone and it
  never assumes `:emax` is monotone) and any target (μ', T') remains reachable by the
  same post-run reweighting. The reweighting exponent is `-β(E - μ'N) - N ln(z0 Λ(T)^3)`,
  so for a target temperature T the factor depends on a shell through Ω alone along the
  line `μ' = μ + k_B T ln(z0 Λ(T)^3)`, and at the run's own μ exactly where
  `z0 Λ(T)^3 = 1` (`reference_activity_temperature` in `AnalysisTools`), the situation
  in which pooling the particle-number sectors is exact; at the run's own μ elsewhere
  the residual `(z0 Λ(T)^3)^{-N}` is carried per recorded shell at a weight-concentration
  cost measured by the returned `N_eff` (of order `(1e5)^N` per shell for argon-mass
  particles at z0V of order unity and room temperature, where that temperature is
  sub-kelvin). A continued block (`initialize=false`) must use the same μ as its
  predecessor. Under a nonzero μ the descent may end at an atom of the ordering
  scalar's law rather than at the ground-state sector; see the stall contract of
  `ideal_gas_referenced_nested_sampling`.

- `compression::Symbol`: The convention charged for an ordinary cull into the
  `log_compression` column, `:geometric` (the default, `-1/n_live`, the mean of `ln t`
  for `t ~ Beta(n_live, 1)`) or `:mean` (`log(n_live/(n_live + 1))`, the historical
  value); plateau-tie evictions charge `log((n_live - 1)/n_live)` under both, and the
  evictions of a block of copies of one configuration are charged as ordinary culls at
  the block's starting live count (see `_copy_tie_block`).
  Bookkeeping only: no walk, acceptance or ordering decision reads it. See
  `NestedSamplingParameters` and `ωᵢ` in `AnalysisTools`.
Two fields carried by sibling parameter structs are deliberately absent. No
`energy_perturbation`: exact energy ties are handled by the plateau-aware eviction
machinery, and perturbing recorded energies would break the exactly-zero closed-form
checks this construction is validated against. No `random_seed`: the lattice
ideal-gas-referenced sibling documents its field as not consumed by the sampling loop;
seed the global RNG before the run instead.
"""
mutable struct AtomisticIGRefGCNSParameters <: SamplingParameters
    mc_steps::Int64
    reference_activity::typeof(1.0u"Å^-3")
    species::Symbol
    initial_step_size::Float64
    step_size::Float64
    step_size_lo::Float64
    step_size_up::Float64
    accept_range::Tuple{Float64,Float64}
    fail_count::Int64
    allowed_fail_count::Int64
    plateau_refill_target::Int64
    refill_fail_budget::Int64
    move_stats::Dict{Symbol,Int}
    n_max::Int64
    chemical_potential::typeof(0.0u"eV")
    compression::Symbol
    plateau_copy_block::Bool
end

# the full positional form without the block classification (a block starts unclassified)
AtomisticIGRefGCNSParameters(args::Vararg{Any,16}) = AtomisticIGRefGCNSParameters(args..., false)

"""
    AtomisticIGRefGCNSParameters(;
        mc_steps=100, reference_activity=0.01u"Å^-3", species=:H,
        initial_step_size=0.5, step_size=0.5, step_size_lo=0.01, step_size_up=2.0,
        accept_range=(0.25, 0.75), fail_count=0, allowed_fail_count=100,
        plateau_refill_target=0, refill_fail_budget=0, move_stats=Dict{Symbol,Int}(),
        n_max=typemax(Int64), chemical_potential=0.0u"eV", compression=:geometric)

Convenience constructor for `AtomisticIGRefGCNSParameters`. `reference_activity` (z0)
must be positive; choose it so z0V sits near the particle-number range of interest, as
post-run reweighting to a target (μ, T) carries a factor `(z/z0)^N` per sample whose
effective sample size degrades away from the reference. A finite `n_max` selects the
bounded construction (see the field docstring); it must be at least 1, and the same
`n_max` must be passed to `gc_thermodynamic_stats_ideal_ref`. `chemical_potential`
selects the ordering scalar Ω = E − μN (Unitful, eV; see the field docstring); the
default keeps the energy ordering bit-for-bit.
"""
function AtomisticIGRefGCNSParameters(;
    mc_steps::Int64=100,
    reference_activity::typeof(1.0u"Å^-3")=0.01u"Å^-3",
    species::Symbol=:H,
    initial_step_size::Float64=0.5,
    step_size::Float64=0.5,
    step_size_lo::Float64=0.01,
    step_size_up::Float64=2.0,
    accept_range::Tuple{Float64,Float64}=(0.25, 0.75),
    fail_count::Int64=0,
    allowed_fail_count::Int64=100,
    plateau_refill_target::Int64=0,
    refill_fail_budget::Int64=0,
    move_stats::Dict{Symbol,Int}=Dict{Symbol,Int}(),
    n_max::Int64=typemax(Int64),
    chemical_potential::typeof(0.0u"eV")=0.0u"eV",
    compression::Symbol=:geometric,
)
    _check_compression(compression)
    if reference_activity <= 0.0u"Å^-3"
        throw(ArgumentError("reference_activity must be positive"))
    end
    if refill_fail_budget < 0
        throw(ArgumentError("refill_fail_budget must be non-negative (0 charges refill failures against allowed_fail_count)"))
    end
    if n_max < 1
        throw(ArgumentError("n_max must be at least 1 (typemax(Int64) selects the unbounded construction)"))
    end
    isfinite(ustrip(chemical_potential)) ||
        throw(ArgumentError("chemical_potential must be finite (a NaN makes every ceiling comparison false)"))
    # a negative zero would map -0.0 energies to +0.0 inside the Ω arithmetic:
    # normalize it to the default's exact +0.0 so the default path is unique
    chemical_potential = iszero(chemical_potential) ? zero(chemical_potential) : chemical_potential
    AtomisticIGRefGCNSParameters(
        mc_steps, reference_activity, species,
        initial_step_size, step_size, step_size_lo, step_size_up, accept_range,
        fail_count, allowed_fail_count, plateau_refill_target, refill_fail_budget, move_stats,
        n_max, chemical_potential, compression, false,
    )
end

# Per-iteration acceptance-ledger columns (order matters: it is the ledger
# schema order when `record_move_rates=true`)
const _MOVE_RATE_COLUMNS = (:move_attempted, :move_accepted, :insert_attempted,
                            :insert_accepted, :delete_attempted, :delete_accepted)
const _CAVITY_RATE_COLUMNS = (:insert_biased_attempted, :insert_biased_accepted)
const _GALILEAN_RATE_COLUMNS = (:galilean_attempted, :galilean_accepted,
                                :galilean_reflect_attempted,
                                :galilean_reflect_evals,
                                :galilean_reflect_accepted)

_move_stats_snapshot(params::SamplingParameters) =
    _move_stats_snapshot(params, _MOVE_RATE_COLUMNS)
_move_stats_snapshot(params::SamplingParameters, cols::Tuple) =
    Tuple(get(params.move_stats, k, 0) for k in cols)

"""
    _move_rate_columns(mc_routine::MCAtomGrandCanonicalMoves) -> Tuple

The per-iteration rate-column set for the atomistic ideal-gas-referenced
ledger, conditional on the routine's active channels: the six base
grand-canonical columns always, the cavity pair when `p_bias > 0` (the run
totals already carry the keys), and the five Galilean counters when
`galilean_steps > 0`. Conditional-on-active-channel keeps the shipped
six-column schema byte-identical for routines that use neither channel.
"""
_move_rate_columns(mc_routine::MCAtomGrandCanonicalMoves) =
    (_MOVE_RATE_COLUMNS...,
     (mc_routine.p_bias > 0 ? _CAVITY_RATE_COLUMNS : ())...,
     (mc_routine.galilean_steps > 0 ? _GALILEAN_RATE_COLUMNS : ())...)
# Canonical (fixed-N) routes: the serial random-walk routines synthesize
# displacement counters driver-side; the reflective route records the
# Galilean segment counters
_move_rate_columns(::Union{MCRandomWalkMaxE,MCRandomWalkClone}) =
    (:move_attempted, :move_accepted)
_move_rate_columns(::MCGalileanWalk) = _GALILEAN_RATE_COLUMNS

# The lattice grand-canonical kernel's stats NamedTuple keys, in kernel
# order (the ledger schema and the kernel contract stay one fact). A
# separate constant from the atomistic set: the two kernels share the
# deletion and biased-insertion names but differ in the displacement family
# and every lattice-only channel.
const _LATTICE_MOVE_RATE_COLUMNS = (:swap_attempted, :swap_accepted,
                                    :swap_null_attempted, :swap_null_accepted,
                                    :cluster_attempted, :cluster_accepted,
                                    :insert_uniform_attempted,
                                    :insert_uniform_accepted,
                                    :insert_biased_attempted,
                                    :insert_biased_accepted,
                                    :delete_attempted, :delete_accepted)

"""
    _warn_min_image_cutoff(pot, config)

Warn once when a potential's finite interaction range exceeds half the smallest
periodic cell edge of `config`: minimum-image truncation is anisotropic in that
regime. Only periodic axes enter the minimum (a nonperiodic axis has no images), and
a cell with no periodic axis never warns. An infinite range never warns (an
untruncated minimum-image Hamiltonian is a deliberate model choice), and potentials
of undeterminable range are skipped.
"""
function _warn_min_image_cutoff(pot, config)
    rng = AbstractPotentials._max_interaction_range(pot)
    rng === missing && return nothing
    isfinite(ustrip(rng)) || return nothing
    cellv = cell_vectors(config)
    pbc = periodicity(config)
    edges = [ustrip(u"Å", cellv[i][i]) for i in 1:3 if pbc[i]]
    isempty(edges) && return nothing
    L_min = minimum(edges)
    if ustrip(u"Å", rng) > L_min / 2
        @warn "The potential's interaction range ($(round(ustrip(u"Å", rng); sigdigits=4)) Å) exceeds half the smallest periodic cell edge ($(round(L_min / 2; sigdigits=4)) Å): minimum-image truncation is anisotropic in this regime."
    end
    return nothing
end

"""
    _atomistic_igref_z0V(liveset::AtomWalkers, params::AtomisticIGRefGCNSParameters)

Validate the liveset for the atomistic ideal-gas-referenced construction (single
unfrozen component per walker, one shared orthorhombic cell) and return the
dimensionless product of the reference activity and the cell volume.
"""
function _atomistic_igref_z0V(liveset::AtomWalkers, params::AtomisticIGRefGCNSParameters)
    isempty(liveset.walkers) && throw(ArgumentError("the liveset carries no walkers"))
    cellv = cell_vectors(liveset.walkers[1].configuration)
    for i in 1:3, j in 1:3
        if i != j && !iszero(ustrip(cellv[i][j]))
            throw(ArgumentError("the atomistic ideal-gas-referenced construction assumes an orthorhombic cell (consistent with pbc_dist); found a nonzero off-diagonal cell component"))
        end
    end
    for walker in liveset.walkers
        walker isa AtomWalker{1} || throw(ArgumentError("every walker must be a single-component AtomWalker{1}"))
        any(walker.frozen) && throw(ArgumentError("the atomistic ideal-gas-referenced construction requires unfrozen walkers"))
        cell_vectors(walker.configuration) == cellv || throw(ArgumentError("all walkers must share one cell"))
    end
    V = cellv[1][1] * cellv[2][2] * cellv[3][3]
    z0V = ustrip(Unitful.NoUnits, params.reference_activity * V)
    if params.n_max != typemax(Int64)
        # Bounded construction: the truncated reference must retain workable
        # mass, or the conditional-Poisson rejection sampler at initialization
        # degenerates into a near-endless loop
        trunc_mass = cdf(Poisson(z0V), params.n_max)
        if trunc_mass < 1e-8
            throw(ArgumentError("the truncated reference mass P(Poisson(z0V) <= n_max) = $trunc_mass is below 1e-8 at z0V = $z0V, n_max = $(params.n_max); lower reference_activity so the reference law overlaps the bounded support"))
        end
    end
    return z0V
end

"""
    _atomistic_igref_z0V(liveset::LJSurfaceWalkers, params::AtomisticIGRefGCNSParameters)

Surface-aware method: the same walker checks as the base (single-component,
unfrozen ADSORBATE walkers, one shared orthorhombic cell), accepting the frozen
external surface and requiring it to share the walkers' cell. Returns z0V folded
from the FULL cell, unconditionally: the reference ideal gas lives in the whole
box, and the substrate region is excluded by the energy ceiling, not by the
reference measure (consistent with the fixed-N stitch's full-prior-volume
convention in `AnalysisTools`).
"""
function _atomistic_igref_z0V(liveset::LJSurfaceWalkers, params::AtomisticIGRefGCNSParameters)
    isempty(liveset.walkers) && throw(ArgumentError("the liveset carries no walkers"))
    cellv = cell_vectors(liveset.walkers[1].configuration)
    for i in 1:3, j in 1:3
        if i != j && !iszero(ustrip(cellv[i][j]))
            throw(ArgumentError("the atomistic ideal-gas-referenced construction assumes an orthorhombic cell (consistent with pbc_dist); found a nonzero off-diagonal cell component"))
        end
    end
    for walker in liveset.walkers
        walker isa AtomWalker{1} || throw(ArgumentError("every walker must be a single-component AtomWalker{1}"))
        any(walker.frozen) && throw(ArgumentError("the atomistic ideal-gas-referenced construction requires unfrozen adsorbate walkers (the surface is the frozen component)"))
        cell_vectors(walker.configuration) == cellv || throw(ArgumentError("all walkers must share one cell"))
    end
    all(liveset.surface.frozen) || throw(ArgumentError("the surface must be fully frozen"))
    cell_vectors(liveset.surface.configuration) == cellv || throw(ArgumentError("the surface must share the walkers' cell: pbc_dist evaluates adsorbate-surface distances in the walker's cell"))
    V = cellv[1][1] * cellv[2][2] * cellv[3][3]
    z0V = ustrip(Unitful.NoUnits, params.reference_activity * V)
    if params.n_max != typemax(Int64)
        # Bounded construction: see the base method
        trunc_mass = cdf(Poisson(z0V), params.n_max)
        if trunc_mass < 1e-8
            throw(ArgumentError("the truncated reference mass P(Poisson(z0V) <= n_max) = $trunc_mass is below 1e-8 at z0V = $z0V, n_max = $(params.n_max); lower reference_activity so the reference law overlaps the bounded support"))
        end
    end
    return z0V
end

"""
    _init_atomistic_igref_walkers!(liveset::AtomWalkers,
                                   params::AtomisticIGRefGCNSParameters,
                                   z0V::Float64)

Initialize walkers as exact i.i.d. draws from the continuous ideal-gas prior at the
reference activity: each walker's particle count is Poisson(z0V) and its positions are
uniform in the cell. Under a finite `params.n_max` the count is drawn from the exact
conditional Poisson on `0:n_max` by rejection — chosen over inverse-CDF sampling
because it consumes the identical RNG stream whenever no draw exceeds the cap, which is
what makes the bounded and unbounded constructions digit-identical away from the cap
(the workable-mass guard in `_atomistic_igref_z0V` bounds the rejection loop).
"""
function _init_atomistic_igref_walkers!(liveset::AtomWalkers,
                                        params::AtomisticIGRefGCNSParameters,
                                        z0V::Float64)
    pot = liveset.potential
    cellv = cell_vectors(liveset.walkers[1].configuration)
    box = (cellv[1][1], cellv[2][2], cellv[3][3])
    for walker in liveset.walkers
        while walker.list_num_par[1] > 0
            remove_particle!(walker, walker.list_num_par[1])
        end
        n = rand(Poisson(z0V))
        while n > params.n_max
            n = rand(Poisson(z0V))
        end
        for _ in 1:n
            pos = SVector(rand() * box[1], rand() * box[2], rand() * box[3])
            insert_particle!(walker, pos, params.species)
        end
        AbstractLiveSets.assign_frozen_energy!(walker, pot)
        assign_energy!(walker, pot)
        # Reset the iteration counter: a stale counter from a reused liveset
        # corrupts the prior-volume bookkeeping
        walker.iter = 0
    end
    return liveset
end

# The Galilean burst needs `interacting_gradient`, which the external-field wrapper does
# not provide (and the burst already refuses nonperiodic cells): refuse the combination
# before any walker is touched.
_refuse_field_galilean(pot, mc_routine::MCAtomGrandCanonicalMoves) = nothing
function _refuse_field_galilean(::ExternalFieldPotential, mc_routine::MCAtomGrandCanonicalMoves)
    mc_routine.galilean_steps > 0 && throw(ArgumentError("the Galilean burst does not support ExternalFieldPotential; use galilean_steps = 0"))
    return nothing
end

"""
    _atomistic_igref_z0V(liveset::GenericAtomWalkers{<:ExternalFieldPotential},
                         params::AtomisticIGRefGCNSParameters)

External-field method: the base method's validations, the field's accessible volume
checked against the cell (a radial disc must fit its cross-section), and the bounded
construction's truncated-mass guard evaluated at z₀V_acc, the mean of the restricted
reference law the initializer draws (the base guard at z₀V_cell would refuse workable
bounded runs in a narrow region). Returns z₀V_cell, the product the kernel's insertion
ratio uses: insertions are proposed uniformly in the cell.
"""
function _atomistic_igref_z0V(liveset::GenericAtomWalkers{<:ExternalFieldPotential},
                              params::AtomisticIGRefGCNSParameters)
    isempty(liveset.walkers) && throw(ArgumentError("the liveset carries no walkers"))
    cfg = liveset.walkers[1].configuration
    cellv = cell_vectors(cfg)
    for i in 1:3, j in 1:3
        if i != j && !iszero(ustrip(cellv[i][j]))
            throw(ArgumentError("the atomistic ideal-gas-referenced construction assumes an orthorhombic cell (consistent with pbc_dist); found a nonzero off-diagonal cell component"))
        end
    end
    for walker in liveset.walkers
        walker isa AtomWalker{1} || throw(ArgumentError("every walker must be a single-component AtomWalker{1}"))
        any(walker.frozen) && throw(ArgumentError("the atomistic ideal-gas-referenced construction requires unfrozen walkers"))
        cell_vectors(walker.configuration) == cellv || throw(ArgumentError("all walkers must share one cell"))
    end
    V = cellv[1][1] * cellv[2][2] * cellv[3][3]
    z0V = ustrip(Unitful.NoUnits, params.reference_activity * V)
    ratio = ustrip(Unitful.NoUnits, accessible_volume(liveset.potential.field, cfg) / V)
    ratio > 0.0 || throw(ArgumentError("the field's accessible region has zero volume in the cell"))
    if params.n_max != typemax(Int64)
        z0V_acc = z0V * ratio
        trunc_mass = cdf(Poisson(z0V_acc), params.n_max)
        if trunc_mass < 1e-8
            throw(ArgumentError("the truncated reference mass P(Poisson(z0V_acc) <= n_max) = $trunc_mass is below 1e-8 at z0V_acc = $z0V_acc, n_max = $(params.n_max); lower reference_activity so the reference law overlaps the bounded support"))
        end
    end
    return z0V
end

"""
    _init_atomistic_igref_walkers!(liveset::GenericAtomWalkers{<:ExternalFieldPotential},
                                   params::AtomisticIGRefGCNSParameters,
                                   z0V::Float64)

External-field method: the reference law restricted to the field's accessible region.
Each walker's particle count is Poisson(z₀V_acc) (conditional on `0:n_max` by the same
rejection as the base method) with V_acc = `accessible_volume(field, cell)`, and each
position is uniform in the region by rejection from the cell (three uniforms per
attempt, redrawn until `accessible`). The draw order is the base method's, so with a
field whose region is the whole cell (V_acc = V_cell) the stream is identical to it.
`z0V` is the cell product the kernel's insertion ratio uses; only the initializer
works at z₀V_acc, and the reduction is called with `V = accessible_volume(field, cell)`.
"""
function _init_atomistic_igref_walkers!(liveset::GenericAtomWalkers{<:ExternalFieldPotential},
                                        params::AtomisticIGRefGCNSParameters,
                                        z0V::Float64)
    pot = liveset.potential
    field = pot.field
    cfg = liveset.walkers[1].configuration
    cellv = cell_vectors(cfg)
    box = (cellv[1][1], cellv[2][2], cellv[3][3])
    V_cell = box[1] * box[2] * box[3]
    ratio = ustrip(Unitful.NoUnits, accessible_volume(field, cfg) / V_cell)
    ratio > 0.0 || throw(ArgumentError("the field's accessible region has zero volume in the cell"))
    z0V_acc = ratio == 1.0 ? z0V : z0V * ratio
    for walker in liveset.walkers
        while walker.list_num_par[1] > 0
            remove_particle!(walker, walker.list_num_par[1])
        end
        n = rand(Poisson(z0V_acc))
        while n > params.n_max
            n = rand(Poisson(z0V_acc))
        end
        for _ in 1:n
            pos = SVector(rand() * box[1], rand() * box[2], rand() * box[3])
            while !accessible(field, pos, cfg)
                pos = SVector(rand() * box[1], rand() * box[2], rand() * box[3])
            end
            insert_particle!(walker, pos, params.species)
        end
        AbstractLiveSets.assign_frozen_energy!(walker, pot)
        assign_energy!(walker, pot)
        walker.iter = 0
    end
    return liveset
end

"""
    _init_atomistic_igref_walkers!(liveset::LJSurfaceWalkers,
                                   params::AtomisticIGRefGCNSParameters,
                                   z0V::Float64)

Surface-aware method: identical reference-law draws (Poisson counts, truncated
under a finite `n_max`; positions uniform in the FULL cell — the substrate is
excluded by the energy ceiling, not the reference measure), with energies
assigned against the frozen surface. Each walker inherits the surface's
`energy_frozen_part` (the read-not-compute convention of `LJSurfaceWalkers`)
before the surface-aware `assign_energy!`.
"""
function _init_atomistic_igref_walkers!(liveset::LJSurfaceWalkers,
                                        params::AtomisticIGRefGCNSParameters,
                                        z0V::Float64)
    pot = liveset.potential
    surface = liveset.surface
    cellv = cell_vectors(liveset.walkers[1].configuration)
    box = (cellv[1][1], cellv[2][2], cellv[3][3])
    for walker in liveset.walkers
        while walker.list_num_par[1] > 0
            remove_particle!(walker, walker.list_num_par[1])
        end
        n = rand(Poisson(z0V))
        while n > params.n_max
            n = rand(Poisson(z0V))
        end
        for _ in 1:n
            pos = SVector(rand() * box[1], rand() * box[2], rand() * box[3])
            insert_particle!(walker, pos, params.species)
        end
        walker.energy_frozen_part = surface.energy_frozen_part
        assign_energy!(walker, pot, surface)
        # Reset the iteration counter: a stale counter from a reused liveset
        # corrupts the prior-volume bookkeeping
        walker.iter = 0
    end
    return liveset
end

"""
    nested_sampling_step!(liveset::AtomWalkers,
                          params::AtomisticIGRefGCNSParameters,
                          mc_routine::MCAtomGrandCanonicalMoves;
                          ns_iteration::Int=0, z0V::Union{Nothing,Float64}=nothing)

Perform one step of atomistic ideal-gas-referenced grand-canonical nested sampling: sort
by the ordering scalar Ω = E − μN (descending; the energy at the default
`chemical_potential = 0.0u"eV"`), handle exact ceiling ties with the plateau-aware
eviction machinery of the canonical atomistic steps (refill walks run the grand-canonical
kernel, so refilled clones may re-enter at a different particle count; the compression
bookkeeping counts walkers, not particle-number sectors), otherwise cull the worst walker
and decorrelate a strictly-below-ceiling clone through `MC_grand_canonical_walk!` under
the z0-weighted prior. Accepted clones (cull and refill alike) have their energies
re-anchored by a from-scratch `interacting_energy` recompute and are re-checked against
the ceiling before entering the live set: the kernel's incremental bookkeeping leaves
rounding dust that would otherwise fragment bit-exact energy plateaus into artificial
sub-levels and admit clones whose true energy sits on, not below, the ceiling. A clone
whose walk accepted no move (cull and refill alike) is its parent unchanged and, when it
lies strictly below the ceiling, is kept (see `_unmoved_clone_below`) and passes through any
Galilean burst like an accepted clone: it ties its parent's Ω exactly unless the burst moved
it, and the pair is later evicted as a block of exact ties, charged as ordinary culls
unless it is an atom such as the empty configuration (see `_copy_tie_block`). A clone
whose walk accepted moves but whose re-anchored Ω is not below the ceiling records
nothing, as before.

# Returns
- `iter`: Iteration number (or `missing` if the step failed).
- `emax`: The energy of the culled walker (with units; `missing` on failure). Under a
  nonzero μ the ceiling the step enforced is the walker's Ω = emax − μ num_particles,
  not this energy.
- `num_particles`: The particle count of the culled walker (`missing` on failure).
- `liveset`: The updated liveset.
- `params`: The updated parameters.
- `log_t`: The log prior-volume compression charged for this cull (`missing` on failure).
"""
function nested_sampling_step!(liveset::AtomWalkers,
                               params::AtomisticIGRefGCNSParameters,
                               mc_routine::MCAtomGrandCanonicalMoves;
                               ns_iteration::Int=0,
                               z0V::Union{Nothing,Float64}=nothing)
    _refuse_field_galilean(liveset.potential, mc_routine)
    z0V === nothing && (z0V = _atomistic_igref_z0V(liveset, params))
    mu = params.chemical_potential
    _sort_by_grand_potential!(liveset, mu)
    ats = liveset.walkers
    pot = liveset.potential
    iter::Union{Missing,Int} = missing
    # The record is (E, N) of the culled walker; the ceiling the step enforces is
    # its Ω = E − μN (the energy at the default mu = 0)
    emax::Union{Missing,typeof(0.0u"eV")} = ats[1].energy
    num_particles::Union{Missing,Int} = ats[1].list_num_par[1]
    omega_max::typeof(0.0u"eV") = _grand_potential(ats[1], mu)
    log_t::Union{Missing,Float64} = missing
    n_live = length(ats)
    n_tied = _tie_block_length(ats, mu)
    if (n_tied >= 2 || params.plateau_refill_target != 0) && n_tied < n_live
        # Plateau block: evict the worst tied walker without replacement
        # (Fowlie-Handley-Su), charging (n_live - 1)/n_live with the shrinking
        # live count (a block of copies: an ordinary cull's charge at its starting
        # live count, `_copy_tie_block`); see the canonical atomistic step for the
        # full contract.
        if params.plateau_refill_target == 0
            params.plateau_refill_target = n_live
            params.plateau_copy_block = _copy_tie_block(ats, n_tied)
        end
        popfirst!(ats)
        update_iter!(liveset)
        iter = liveset.walkers[1].iter
        log_t = _tie_eviction_log_t(n_live, params)
        if n_tied == 1
            # The plateau is exhausted: refill by cloning survivors and
            # decorrelating strictly below the plateau energy with the
            # grand-canonical kernel (volume-neutral; no ledger row).
            refill_fails = 0
            refill_budget = params.refill_fail_budget > 0 ? params.refill_fail_budget : params.allowed_fail_count
            while length(ats) < params.plateau_refill_target && refill_fails < refill_budget
                at_r = deepcopy(rand(ats))
                accept_r, rate_r, at_r, _ = MC_grand_canonical_walk!(
                    _gc_walk_length(params, mc_routine, at_r.list_num_par[1]), at_r, pot, omega_max;
                    z0V=z0V, species=params.species,
                    p_move=mc_routine.p_move, p_insert=mc_routine.p_insert,
                    step_size=params.step_size, n_max=params.n_max,
                    p_bias=mc_routine.p_bias, bias_radius=mc_routine.bias_radius,
                    bias_grid=mc_routine.bias_grid, mu=mu)
                # a clone whose walk accepted no move is kept (`_unmoved_clone_below`)
                kept_r = _unmoved_clone_below(accept_r, rate_r, _grand_potential(at_r, mu), omega_max)
                # the burst runs on a kept clone too: gating it on the walk's outcome
                # would break the composition's invariance
                burst_r = (accept_r || kept_r) && mc_routine.galilean_steps > 0 && at_r.list_num_par[1] > 0
                if burst_r
                    # Optional reflective decorrelation burst at the clone's
                    # current particle count; measure-preserving at fixed N, so
                    # the composition preserves the constrained reference
                    # N is fixed inside a burst, so the Ω ceiling is the per-sector
                    # energy ceiling Ω* + μN (an exact zero addend at mu = 0; the sum
                    # can sit an ulp from the culled energy, and the re-anchor check
                    # on Ω below remains the authoritative gate)
                    MC_galilean_walk!(mc_routine.galilean_steps, at_r, pot,
                                      omega_max + mu * at_r.list_num_par[1];
                                      step_size=mc_routine.galilean_step_size,
                                      n_refresh=mc_routine.galilean_n_refresh)
                end
                if accept_r || burst_r
                    # Re-anchor the clone's energy from scratch: the kernel's
                    # incremental bookkeeping leaves dust that would fragment
                    # bit-exact plateaus and admit sub-ceiling dust crossings
                    at_r.energy = interacting_energy(at_r.configuration, pot,
                        at_r.list_num_par, at_r.frozen) + at_r.energy_frozen_part
                    below_r = _grand_potential(at_r, mu) < omega_max
                    accept_r &= below_r
                    kept_r &= below_r
                end
                if accept_r || kept_r
                    push!(ats, at_r)
                else
                    refill_fails += 1
                end
            end
            length(ats) < params.plateau_refill_target && @warn "Plateau refill left the live set at $(length(ats)) of $(params.plateau_refill_target) walkers after $(refill_fails) failed decorrelation attempts; subsequent culls are charged with the actual live count."
            params.plateau_refill_target = 0
            params.plateau_copy_block = false
        end
        # Step-size adaptation and move-stats accumulation stay off inside
        # plateau blocks by design: refill walks run under a fixed plateau
        # ceiling, and their acceptance is not representative of ordinary culls
        return iter, emax, num_particles, liveset, params, log_t
    end
    # Ordinary cull: strictly-below-ceiling parent selection, mirroring the
    # lattice ideal-gas-referenced step. Two terminal shapes count a failed
    # replacement without a walk, so the stall contract fires: a live set
    # reduced to one walker by refill failures has no parent to clone (the
    # shipped code drew a parent from an empty range); and, under a nonzero
    # chemical potential, a live set tied in its entirety on one Ω (an atom of
    # the ordering scalar's law, the empty configuration over a substrate),
    # whose interior below carries at most a fraction of order 1/K of the
    # atom's mass. Ordinary culls through such an atom would charge K/(K+1)
    # per empty and misstate the mass below by up to a factor of order K; the
    # mass is charged to the atom instead (the reduction's live tail). At the
    # default mu = 0 the branch is off and the shipped walk is attempted.
    if n_live < 2 || (n_tied == n_live && !iszero(mu))
        params.fail_count += 1
        return iter, missing, missing, liveset, params, log_t
    end
    eligible = [k for k in 2:n_live if _grand_potential(ats[k], mu) < omega_max]
    parent_idx = isempty(eligible) ? rand(2:n_live) : rand(eligible)
    to_walk = deepcopy(ats[parent_idx])
    accept, rate, to_walk, move_stats = MC_grand_canonical_walk!(
        _gc_walk_length(params, mc_routine, to_walk.list_num_par[1]), to_walk, pot, omega_max;
        z0V=z0V, species=params.species,
        p_move=mc_routine.p_move, p_insert=mc_routine.p_insert,
        step_size=params.step_size, n_max=params.n_max,
        p_bias=mc_routine.p_bias, bias_radius=mc_routine.bias_radius,
        bias_grid=mc_routine.bias_grid, mu=mu)
    # A clone whose walk accepted no move is kept (`_unmoved_clone_below`)
    kept = _unmoved_clone_below(accept, rate, _grand_potential(to_walk, mu), omega_max)
    # the burst runs on a kept clone too: gating it on the walk's outcome would break the
    # composition's invariance
    burst = (accept || kept) && mc_routine.galilean_steps > 0 && to_walk.list_num_par[1] > 0
    if burst
        # Optional reflective decorrelation burst (see the refill branch).
        # Its counters accumulate immediately, unconditionally on the
        # subsequent re-anchor outcome: the burst's cost is paid either way,
        # and the delta ledger's fold-forward semantics keep the per-column
        # closure against the run totals exact. Refill-branch bursts stay
        # unaccumulated, per the plateau contract.
        # per-sector energy ceiling Ω* + μN (see the refill branch)
        _, _, _, gal_stats = MC_galilean_walk!(mc_routine.galilean_steps,
                          to_walk, pot, omega_max + mu * to_walk.list_num_par[1];
                          step_size=mc_routine.galilean_step_size,
                          n_refresh=mc_routine.galilean_n_refresh)
        _accumulate_move_stats!(params, gal_stats)
    end
    if accept || burst
        # Re-anchor the clone's energy from scratch (see the refill branch)
        to_walk.energy = interacting_energy(to_walk.configuration, pot,
            to_walk.list_num_par, to_walk.frozen) + to_walk.energy_frozen_part
        below = _grand_potential(to_walk, mu) < omega_max
        accept &= below
        kept &= below
    end
    if accept || kept
        push!(ats, to_walk)
        popfirst!(ats)
        update_iter!(liveset)
        # `fail_count` still counts consecutive walks that accepted no move
        params.fail_count = accept ? 0 : params.fail_count + 1
        iter = liveset.walkers[1].iter
        log_t = _ordinary_cull_log_t(n_live, params.compression)
    else
        emax = missing
        num_particles = missing
        params.fail_count += 1
    end
    _accumulate_move_stats!(params, move_stats)
    if mc_routine.step_rate_source === :move
        # Displacement-only adaptation: skip when the walk attempted no
        # displacement (nothing to adapt on)
        if move_stats.move_attempted > 0
            adjust_step_size(params, move_stats.move_accepted / move_stats.move_attempted;
                             range=params.accept_range)
        end
    else
        adjust_step_size(params, rate; range=params.accept_range)
    end
    return iter, emax, num_particles, liveset, params, log_t
end

"""
    nested_sampling_step!(liveset::LJSurfaceWalkers,
                          params::AtomisticIGRefGCNSParameters,
                          mc_routine::MCAtomGrandCanonicalMoves;
                          ns_iteration::Int=0, z0V::Union{Nothing,Float64}=nothing)

Surface-aware method of the atomistic ideal-gas-referenced step: identical to the
`AtomWalkers` method except every decorrelation and refill walk runs the
surface-aware grand-canonical kernel against the liveset's frozen surface, and
every energy re-anchor recomputes against the surface. The cavity-biased
insertion channel and the Galilean burst are not surface-aware, so a routine
with `p_bias > 0` or `galilean_steps > 0` is rejected at step entry (a loud
`ArgumentError` before any walker is touched, mirroring the canonical surface
step's routine validation).
"""
function nested_sampling_step!(liveset::LJSurfaceWalkers,
                               params::AtomisticIGRefGCNSParameters,
                               mc_routine::MCAtomGrandCanonicalMoves;
                               ns_iteration::Int=0,
                               z0V::Union{Nothing,Float64}=nothing)
    mc_routine.p_bias > 0 && throw(ArgumentError("the cavity-biased insertion channel is not surface-aware; use p_bias = 0 with LJSurfaceWalkers"))
    mc_routine.galilean_steps > 0 && throw(ArgumentError("the Galilean burst is not surface-aware; use galilean_steps = 0 with LJSurfaceWalkers"))
    z0V === nothing && (z0V = _atomistic_igref_z0V(liveset, params))
    mu = params.chemical_potential
    _sort_by_grand_potential!(liveset, mu)
    ats = liveset.walkers
    pot = liveset.potential
    surface = liveset.surface
    iter::Union{Missing,Int} = missing
    # The record is (E, N) of the culled walker; the ceiling the step enforces is
    # its Ω = E − μN (the energy at the default mu = 0)
    emax::Union{Missing,typeof(0.0u"eV")} = ats[1].energy
    num_particles::Union{Missing,Int} = ats[1].list_num_par[1]
    omega_max::typeof(0.0u"eV") = _grand_potential(ats[1], mu)
    log_t::Union{Missing,Float64} = missing
    n_live = length(ats)
    n_tied = _tie_block_length(ats, mu)
    if (n_tied >= 2 || params.plateau_refill_target != 0) && n_tied < n_live
        # Plateau block: evict the worst tied walker without replacement
        # (Fowlie-Handley-Su), charging (n_live - 1)/n_live with the shrinking
        # live count (a block of copies: an ordinary cull's charge at its starting
        # live count, `_copy_tie_block`); see the canonical atomistic step for the
        # full contract.
        if params.plateau_refill_target == 0
            params.plateau_refill_target = n_live
            params.plateau_copy_block = _copy_tie_block(ats, n_tied)
        end
        popfirst!(ats)
        update_iter!(liveset)
        iter = liveset.walkers[1].iter
        log_t = _tie_eviction_log_t(n_live, params)
        if n_tied == 1
            # The plateau is exhausted: refill by cloning survivors and
            # decorrelating strictly below the plateau energy with the
            # surface-aware grand-canonical kernel (volume-neutral; no ledger row).
            refill_fails = 0
            refill_budget = params.refill_fail_budget > 0 ? params.refill_fail_budget : params.allowed_fail_count
            while length(ats) < params.plateau_refill_target && refill_fails < refill_budget
                at_r = deepcopy(rand(ats))
                accept_r, rate_r, at_r, _ = MC_grand_canonical_walk!(
                    _gc_walk_length(params, mc_routine, at_r.list_num_par[1]), at_r, pot, omega_max, surface;
                    z0V=z0V, species=params.species,
                    p_move=mc_routine.p_move, p_insert=mc_routine.p_insert,
                    step_size=params.step_size, n_max=params.n_max, mu=mu)
                # a clone whose walk accepted no move is kept (`_unmoved_clone_below`)
                kept_r = _unmoved_clone_below(accept_r, rate_r, _grand_potential(at_r, mu), omega_max)
                if accept_r
                    # Re-anchor the clone's energy from scratch (see the
                    # AtomWalkers method), against the surface
                    at_r.energy = interacting_energy(at_r.configuration, pot,
                        at_r.list_num_par, at_r.frozen, surface.configuration) + at_r.energy_frozen_part
                    accept_r = _grand_potential(at_r, mu) < omega_max
                end
                if accept_r || kept_r
                    push!(ats, at_r)
                else
                    refill_fails += 1
                end
            end
            length(ats) < params.plateau_refill_target && @warn "Plateau refill left the live set at $(length(ats)) of $(params.plateau_refill_target) walkers after $(refill_fails) failed decorrelation attempts; subsequent culls are charged with the actual live count."
            params.plateau_refill_target = 0
            params.plateau_copy_block = false
        end
        # Step-size adaptation and move-stats accumulation stay off inside
        # plateau blocks by design: refill walks run under a fixed plateau
        # ceiling, and their acceptance is not representative of ordinary culls
        return iter, emax, num_particles, liveset, params, log_t
    end
    # Ordinary cull: strictly-below-ceiling parent selection, mirroring the
    # lattice ideal-gas-referenced step. Two terminal shapes count a failed
    # replacement without a walk, so the stall contract fires: a live set
    # reduced to one walker by refill failures has no parent to clone (the
    # shipped code drew a parent from an empty range); and, under a nonzero
    # chemical potential, a live set tied in its entirety on one Ω (an atom of
    # the ordering scalar's law, the empty configuration over a substrate),
    # whose interior below carries at most a fraction of order 1/K of the
    # atom's mass. Ordinary culls through such an atom would charge K/(K+1)
    # per empty and misstate the mass below by up to a factor of order K; the
    # mass is charged to the atom instead (the reduction's live tail). At the
    # default mu = 0 the branch is off and the shipped walk is attempted.
    if n_live < 2 || (n_tied == n_live && !iszero(mu))
        params.fail_count += 1
        return iter, missing, missing, liveset, params, log_t
    end
    eligible = [k for k in 2:n_live if _grand_potential(ats[k], mu) < omega_max]
    parent_idx = isempty(eligible) ? rand(2:n_live) : rand(eligible)
    to_walk = deepcopy(ats[parent_idx])
    accept, rate, to_walk, move_stats = MC_grand_canonical_walk!(
        _gc_walk_length(params, mc_routine, to_walk.list_num_par[1]), to_walk, pot, omega_max, surface;
        z0V=z0V, species=params.species,
        p_move=mc_routine.p_move, p_insert=mc_routine.p_insert,
        step_size=params.step_size, n_max=params.n_max, mu=mu)
    # A clone whose walk accepted no move is kept (`_unmoved_clone_below`)
    kept = _unmoved_clone_below(accept, rate, _grand_potential(to_walk, mu), omega_max)
    if accept
        # Re-anchor the clone's energy from scratch (see the AtomWalkers
        # method), against the surface
        to_walk.energy = interacting_energy(to_walk.configuration, pot,
            to_walk.list_num_par, to_walk.frozen, surface.configuration) + to_walk.energy_frozen_part
        accept = _grand_potential(to_walk, mu) < omega_max
    end
    if accept || kept
        push!(ats, to_walk)
        popfirst!(ats)
        update_iter!(liveset)
        # `fail_count` still counts consecutive walks that accepted no move
        params.fail_count = accept ? 0 : params.fail_count + 1
        iter = liveset.walkers[1].iter
        log_t = _ordinary_cull_log_t(n_live, params.compression)
    else
        emax = missing
        num_particles = missing
        params.fail_count += 1
    end
    _accumulate_move_stats!(params, move_stats)
    if mc_routine.step_rate_source === :move
        # Displacement-only adaptation: skip when the walk attempted no
        # displacement (nothing to adapt on)
        if move_stats.move_attempted > 0
            adjust_step_size(params, move_stats.move_accepted / move_stats.move_attempted;
                             range=params.accept_range)
        end
    else
        adjust_step_size(params, rate; range=params.accept_range)
    end
    return iter, emax, num_particles, liveset, params, log_t
end

"""
    _reanchor_igref_energies!(liveset)

Recompute every walker's energy from scratch (the surface-aware method evaluates
against the liveset's frozen surface). Used by the driver's `initialize=false`
path so a restored live set enters the loop with energies consistent with the
run's potential, whatever precision its serialized positions carried.
"""
function _reanchor_igref_energies!(liveset::AtomWalkers)
    for w in liveset.walkers
        w.energy = interacting_energy(w.configuration, liveset.potential,
            w.list_num_par, w.frozen) + w.energy_frozen_part
    end
    return liveset
end

function _reanchor_igref_energies!(liveset::LJSurfaceWalkers)
    for w in liveset.walkers
        # Inherit the surface's frozen-part energy before re-anchoring (the
        # LJSurfaceWalkers convention): a live set rebuilt from serialized
        # positions with assign_energy=false, or hand-built walkers at the
        # field's 0.0 default, would otherwise re-enter the ladder in a
        # different energy convention than the first block's ledger
        w.energy_frozen_part = liveset.surface.energy_frozen_part
        w.energy = interacting_energy(w.configuration, liveset.potential,
            w.list_num_par, w.frozen, liveset.surface.configuration) + w.energy_frozen_part
    end
    return liveset
end

"""
    ideal_gas_referenced_nested_sampling(liveset::AtomWalkers,
                                         params::AtomisticIGRefGCNSParameters,
                                         n_steps::Int64,
                                         mc_routine::MCAtomGrandCanonicalMoves,
                                         save_strategy::DataSavingStrategy;
                                         observables=nothing,
                                         dead_point_callback=nothing,
                                         stop_on_stall::Bool=true,
                                         record_move_rates::Bool=false,
                                         initialize::Bool=true)

Run the atomistic ideal-gas-referenced grand-canonical nested sampling loop. Walkers
are initialized as exact i.i.d. draws from the continuous ideal-gas prior at the
reference activity (particle counts Poisson(z0V), positions uniform in the cell), then
the loop iterates: remove the walker of highest ordering scalar Ω = E − μN (the energy
at the default `chemical_potential = 0.0u"eV"`), record (E, N, log-compression) and,
under a nonzero μ, Ω, replace with a strictly-below-ceiling clone decorrelated by the
grand-canonical kernel under the z0-weighted prior. Exact ceiling ties are handled by
the plateau-aware eviction machinery. The temperature never enters the run; the
chemical potential enters only the ordering scalar, never the acceptance ratios or the
reference measure, so the recorded (E, N) ledger reduces with
`gc_thermodynamic_stats_ideal_ref` to any target (μ', T') exactly as an energy-sorted
ledger does (see the `chemical_potential` field docstring of
`AtomisticIGRefGCNSParameters`).

Stall contract: when `params.fail_count` reaches `params.allowed_fail_count`, the driver
warns once and, with `stop_on_stall=true` (the default), returns the partial ledger and
the intact live set instead of consuming the remaining iteration budget on proposals
that cannot be accepted. A fully degenerate live set (every configuration at exactly one
energy, the zero-interaction limit) is a legitimate terminal state whose entire prior
mass sits in the live set; the subsequent ledger reduction is then exact. Under a
nonzero `chemical_potential` the descent ends either in the ground-state sector of that
μ or at an atom of the ordering scalar's law, most commonly the empty configuration
over a frozen substrate (every empty walker carries the identical Ω, its
`energy_frozen_part`): once every walker sits on that atom no proposal can go strictly
below it, the stall fires, and the returned record is complete with the atom's
reference mass in the live tail. That stall does not certify that the ground-state
sector of that μ was reached: when the region below the atom carries far less prior
mass than the atom itself, the live set reaches the atom before any walker lands in
that region, and its mass is charged to the atom: under a nonzero μ a live set tied in
its entirety on one Ω never attempts a replacement walk (the interior below such an
atom carries at most a fraction of order 1/K of its mass, which ordinary culls charging
K/(K+1) per walker would misstate by up to a factor of order K), so the stall fires
after `allowed_fail_count` counted failures. A plateau whose survivors all sit on
such an atom refills only with copies of it (isolated particles of a truncated pair potential share
one exact energy, so at a nonzero μ every N = 1 walker sits on one Ω, and the refill
clones the survivors below it, which are the empties): such a clone stays strictly below
the plateau only by accepting no move, and the refill keeps it, whatever bound clusters
of negligible prior mass also lie below; the live set refills with copies of the atom,
which a subsequent step finds tied in its entirety, so the stall contract fires there
too. A live set reduced to a single walker (by refill walks that accepted moves but
whose re-anchored Ω is not below the plateau) counts every subsequent replacement as
failed rather than drawing a parent from an empty range. `fail_count` counts
consecutive steps whose replacement walk accepted no move, kept clones included, steps
whose moved clone is not below the ceiling after its re-anchor, and
steps that attempted no walk; the stall stop follows the ledger push, so the row of a
step that kept its clone is recorded before the run stops.
With `stop_on_stall=false` the driver keeps the warn-and-continue contract of the sibling
loops (the failure counter is reset, the step size is reset to
`params.initial_step_size` following the canonical loop's contract, and the loop
continues).

With `record_move_rates=true` the ledger gains the per-iteration acceptance columns
`[:move_attempted, :move_accepted, :insert_attempted, :insert_accepted,
:delete_attempted, :delete_accepted]`, recorded as the change in the run-total
counters since the previous recorded row: the production diagnostic for how the
per-channel acceptances evolve with descent depth. The column set is conditional
on the routine's active channels: `p_bias > 0` adds the cavity pair
`[:insert_biased_attempted, :insert_biased_accepted]` (subsets of the insertion
columns), and `galilean_steps > 0` adds the five Galilean counters
`[:galilean_attempted, :galilean_accepted, :galilean_reflect_attempted,
:galilean_reflect_evals, :galilean_reflect_accepted]` accumulated from every
ordinary-cull burst (unconditionally on the subsequent re-anchor outcome, so
every paid burst appears in some row's delta). A trailing `:step_size` column
records the adapted step size at each row push. A recorded row also carries the
attempts of any failed replacements since the previous row; plateau-eviction
rows run no decorrelation walk of their own, and refill-walk counters
(including refill bursts) are deliberately not accumulated. The recorded
columns sum exactly to the `move_stats` run totals accumulated through the
last recorded row. The names are reserved ledger columns, rejected as
observable names.

Observable callbacks must handle empty configurations: under this construction a
walker's particle count may be zero.

An `LJSurfaceWalkers` liveset dispatches the surface-aware path: initialization
inherits the surface's `energy_frozen_part` and assigns energies against the frozen
surface, and every decorrelation and refill walk runs the surface-aware kernel. The
cavity-biased insertion channel and the Galilean burst are not surface-aware and are
rejected at step entry. The reference measure is unchanged: Poisson counts (truncated
under a finite `n_max`), positions uniform in the FULL cell, z0V folded from the full
cell — the substrate excludes volume through the energy ceiling, not the measure.

A live set under an `ExternalFieldPotential` (a `GenericAtomWalkers` whose potential is the
wrapper) targets the reference measure restricted to the field's accessible region: counts
Poisson(z0V_acc) with V_acc = `accessible_volume(field, cell)`, positions uniform in the
region, while the kernel keeps its full-cell insertion ratio at z0V_cell (proposals outside
the region carry `+Inf` and fail). Reduce such a ledger with `V = accessible_volume(field,
cell)`, not the cell volume. The Galilean burst is refused with the wrapper.

With `initialize=false` the driver trusts the supplied live set instead of drawing a
fresh one: particle counts, positions, and the walkers' `iter` counters continue a
previous run (the ledger's `iter` keying stays consistent when every walker carries
the same `iter`, which a continued live set does). Walker energies are re-anchored
from scratch on entry (surface livesets also re-inherit the surface's
`energy_frozen_part`), so a live set restored from serialized positions enters the
loop consistent with the run's potential. Under a finite `n_max` the restored counts
must respect the cap; a violating walker is rejected with an `ArgumentError`. The
continuation contract the caller owns: the same `reference_activity`, potential,
`species`, `n_max`, and `chemical_potential` as the first block (none of these can be
validated against a bare live set, and a mismatch produces a chimera ledger whose
blocks sample different constrained reference measures, or, for μ, the same measure
under two different ceilings); and a run stopped mid-plateau-eviction resumes the
eviction with the refill target the parameters carry (`plateau_refill_target` is kept
on entry when `initialize=false`; a driver that rebuilds its parameters from a
checkpoint must restore it, and `plateau_copy_block`, there), so the walkers evicted before the boundary are
refilled once the plateau is exhausted; a continuation entered with a zero target
re-derives it from the current, reduced live count and never refills them (the
compression bookkeeping stays exact either way, since every charge uses the actual
live count).

# Returns
- `df::DataFrame`: Columns `[:iter, :emax, :num_particles, :log_compression, :n_live]`, plus
  `:omega` (the culled walker's Ω = E − μN) under a nonzero `chemical_potential`, plus
  the acceptance columns when requested, plus one column per requested observable.
  Runs in which no step records a row return the schema with no rows.
- `liveset::AtomWalkers`: The final liveset (surviving walkers).
- `params::AtomisticIGRefGCNSParameters`: Updated parameters.
"""
function ideal_gas_referenced_nested_sampling(liveset::AtomWalkers,
                                              params::AtomisticIGRefGCNSParameters,
                                              n_steps::Int64,
                                              mc_routine::MCAtomGrandCanonicalMoves,
                                              save_strategy::DataSavingStrategy;
                                              observables::Union{Nothing,AbstractVector{<:Pair{Symbol,<:Any}}}=nothing,
                                              dead_point_callback::Union{Nothing,Function}=nothing,
                                              stop_on_stall::Bool=true,
                                              record_move_rates::Bool=false,
                                              initialize::Bool=true)
    _refuse_field_galilean(liveset.potential, mc_routine)
    z0V = _atomistic_igref_z0V(liveset, params)
    _warn_min_image_cutoff(liveset.potential, liveset.walkers[1].configuration)
    if initialize
        _init_atomistic_igref_walkers!(liveset, params, z0V)
    else
        if params.n_max != typemax(Int64) &&
           any(w.list_num_par[1] > params.n_max for w in liveset.walkers)
            throw(ArgumentError("initialize=false: a supplied walker exceeds the bounded construction's n_max = $(params.n_max)"))
        end
        _reanchor_igref_energies!(liveset)
    end

    # Parameter-reuse hazards: runtime state never leaks between runs. The
    # plateau refill target is the one runtime field a CONTINUATION owns: a
    # chunked driver that re-enters mid-eviction (initialize=false) must carry
    # it, or the target is re-derived from the reduced live count and the
    # walkers evicted before the boundary are never refilled (a permanent
    # shrink of the live set with exact but coarser compression)
    initialize && (params.plateau_refill_target = 0; params.plateau_copy_block = false)
    params.fail_count = 0
    empty!(params.move_stats)

    mu = params.chemical_potential
    # A nonzero chemical potential adds the :omega column (the culled walker's
    # Ω = E − μN, the ordering scalar); the default schema is unchanged
    omega_active = !iszero(mu)
    df = DataFrame(iter=Int[], emax=Float64[], num_particles=Int[], log_compression=Float64[], n_live=Int[])
    omega_active && (df[!, :omega] = Float64[])
    rate_cols = _move_rate_columns(mc_routine)
    if record_move_rates
        for name in rate_cols
            df[!, name] = Int[]
        end
        df[!, :step_size] = Float64[]
    end
    if observables !== nothing
        _validate_observables(observables, liveset)
        for (name, _) in observables
            df[!, name] = Float64[]
        end
    end
    culled = nothing
    empty_frame_warned = false
    rate_prev = record_move_rates ? _move_stats_snapshot(params, rate_cols) : nothing

    for i in 1:n_steps
        print_info = i % save_strategy.n_info == 0
        # The save layer cannot represent a zero-atom frame, and this
        # construction produces empty walkers by design (the reference measure
        # puts mass e^{-z0V} on N = 0): skip those writes with one warning
        if length(liveset.walkers[1].configuration) > 0
            write_walker_every_n(liveset.walkers[1], i, save_strategy)
        elseif !empty_frame_warned
            @warn "Skipping trajectory/live-set writes that would contain a zero-atom frame: the save layer cannot represent one."
            empty_frame_warned = true
        end

        if observables !== nothing || dead_point_callback !== nothing
            # Pre-sort with the step's own comparator (Ω = E − μN, descending;
            # the energy at mu = 0) and hold the walker the step will cull;
            # see `nested_sampling`.
            _sort_by_grand_potential!(liveset, mu)
            culled = liveset.walkers[1]
        end

        # the live count the step culls from, recorded beside log_compression
        n_live_row = length(liveset.walkers)
        iter, emax, n_par, liveset, params, log_t = nested_sampling_step!(
            liveset, params, mc_routine; ns_iteration=i, z0V=z0V)

        @debug "Atomistic IG-ref GC-NS step $i, iter: $iter, emax: $emax, N: $n_par"

        # The stall stop follows the ledger push below, so the row of a step
        # that kept its clone is recorded before the run stops; the warn-and-reset
        # branch keeps its place (the step-size column records the reset value)
        stalled = stop_on_stall && params.fail_count >= params.allowed_fail_count
        if !stop_on_stall && params.fail_count >= params.allowed_fail_count
            @warn "Atomistic IG-ref GC-NS: Failed $(params.allowed_fail_count) times in a row. Reset step size!"
            params.fail_count = 0
            params.step_size = params.initial_step_size
        end

        if !(iter isa typeof(missing))
            if culled !== nothing
                (emax == culled.energy && n_par == culled.list_num_par[1]) || error(
                    "Atomistic IG-ref GC-NS observable recording: dead-point/observable " *
                    "pairing lost (step culled a walker with energy $emax and " *
                    "N = $n_par, but the pre-sorted worst walker had $(culled.energy) " *
                    "and N = $(culled.list_num_par[1]))")
            end
            if record_move_rates
                snap = _move_stats_snapshot(params, rate_cols)
                # step_size is recorded at row push, after the iteration's
                # adjustment (the last recorded row carries the final value)
                rate_row = (snap .- rate_prev..., params.step_size)
                rate_prev = snap
            else
                rate_row = ()
            end
            # The recorded Ω is formed by the step's own expression on the same
            # values, so it equals the ceiling the step enforced bit-for-bit
            omega_row = omega_active ? ((emax - mu * n_par).val,) : ()
            if observables === nothing
                push!(df, (iter, emax.val, n_par, log_t, n_live_row, omega_row..., rate_row...))
            else
                push!(df, (iter, emax.val, n_par, log_t, n_live_row, omega_row..., rate_row...,
                           (Float64(f(culled.configuration)) for (_, f) in observables)...))
            end
            dead_point_callback === nothing || dead_point_callback(iter, culled)
        end

        if print_info && !(iter isa typeof(missing))
            @info "Atomistic IG-ref GC-NS iter: $(iter), E: $(emax), N: $(n_par)"
        elseif print_info && iter isa typeof(missing)
            @info "Atomistic IG-ref GC-NS MC move failed, step: $(i)"
        end

        if stalled
            # the break leaves fail_count at threshold
            @warn "Atomistic IG-ref GC-NS: $(params.allowed_fail_count) consecutive steps without an accepted replacement walk; returning the partial ledger and the intact live set (stop_on_stall=true)."
            break
        end

        write_df_every_n(df, i, save_strategy)
        if all(w -> length(w.configuration) > 0, liveset.walkers)
            write_ls_every_n(liveset, i, save_strategy)
        elseif !empty_frame_warned
            @warn "Skipping trajectory/live-set writes that would contain a zero-atom frame: the save layer cannot represent one."
            empty_frame_warned = true
        end
    end

    return df, liveset, params
end
