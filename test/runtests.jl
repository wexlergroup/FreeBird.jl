using Distributed
addprocs(2)

@everywhere using FreeBird

using Statistics
using StaticArrays
using DataFrames

using Unitful
using Unitful: DimensionError
using AtomsBase
using ExtXYZ
using Test

include("test-AbstractHamiltonians.jl")

include("test-AbstractLiveSets.jl")

include("test-AbstractPotentials.jl")

include("test-AbstractWalkers.jl")

include("test-AtomicLattice.jl")
include("test-AtomicLattice-geometry.jl")
include("test-AtomicLattice-literature.jl")

include("test-AnalysisTools.jl")

include("test-EnergyEval.jl")

include("test-EnergyEval-forces.jl")

include("test-EnergyEval-clusters.jl")

include("test-lattice-site-deltas.jl")

include("test-MonteCarloMoves.jl")

include("test-gc-stream-independence.jl")

include("test-lattice-site-draws.jl")

include("test-SamplingSchemes/test-SamplingSchemes.jl")

include("test-FreeBirdIO.jl")

include("test-lattice-random-walks.jl")
