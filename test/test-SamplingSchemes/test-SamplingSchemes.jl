@testset "SamplingSchemes Tests" begin
    
    # test exact enumeration
    include("test-exact_enumeration.jl")
    # test nested sampling
    include("test-nested_sampling.jl")
    # test NVT Monte Carlo
    include("test-nvt_monte_carlo.jl")
include("test-muvt-monte-carlo.jl")
include("test-atomistic-gc-interacting-regressions.jl")
    # test Wang-Landau
    include("test-wang_landau.jl")
    # test grand-canonical nested sampling
    include("test-grand_canonical_ns.jl")
    # test ideal-gas-referenced grand-canonical nested sampling
    include("test-ideal-gas-ref-gcns.jl")
    # the lattice nested-sampling steps keep a clone whose walk accepted no move
    include("test-lattice-unmoved-clone.jl")
    include("test-lattice-carried-perturbation.jl")
    # seeded trajectory pins for the lattice grand-canonical kernels/drivers
    include("test-lattice-gc-trajectory-pins.jl")
    # seeded trajectory pins for the fixed-N lattice walk kernel and drivers
    include("test-fixed-n-lattice-pins.jl")
    # capstone regressions for the copy-free/incremental/ledger round
    include("test-lattice-gc-scaling-regressions.jl")
    # test atomistic ideal-gas-referenced grand-canonical nested sampling
    include("test-atomistic-igref-gcns.jl")
    # absolute seeded pins for the atomistic ideal-gas-referenced driver
    include("test-atomistic-igref-driver-pins.jl")
    # absolute seeded pins for the surface, Galilean, and driver paths of the same route
    include("test-atomistic-igref-path-pins.jl")
    # test the atomistic ideal-gas-referenced ledger assembly
    include("test-atomistic-igref-stats.jl")
    # test the surface-aware ideal-gas-referenced route
    include("test-atomistic-igref-surface.jl")
    # test the chemical-potential ordering of the atomistic ideal-gas-referenced route
    include("test-atomistic-igref-omega.jl")
    # cross-construction regressions for the chemical-potential-ordered route
    include("test-atomistic-igref-omega-regressions.jl")
    # test the ideal-gas-referenced effective-sample-size reductions
    include("test-igref-ess.jl")
    # regression coverage for the continuous-space grand-canonical route
    include("test-atomistic-gc-regressions.jl")
    # one-body external fields on the atomistic samplers
    include("test-atomistic-external-fields.jl")
    # test atomistic GC-NS fixed-N post-processing (ideal gas reference)
    include("test-atomistic-gcns-fixed-n.jl")
    # test lattice GC-NS fixed-N post-processing
    include("test-lattice-gcns-fixed-n.jl")
    # test hard-core lattice models (finite-J athermal recipe)
    include("test-hard-core-lattices.jl")
    # test per-dead-point observable recording and its post-processing
    include("test-ns-observables.jl")
    # test plateau-aware tie eviction in the serial atomistic NS steps
    include("test-ns-plateau-ties.jl")
    # the serial atomistic nested-sampling steps keep a clone whose walk accepted no move
    include("test-atomistic-unmoved-clone.jl")
    # the canonical displacement walks store the whole energy of the walked configuration
    include("test-atomistic-walk-energy.jl")
    # test the compression conventions of the per-cull charge and the iteration-based reductions,
    # and the n_live ledger column
    include("test-compression-convention.jl")

end