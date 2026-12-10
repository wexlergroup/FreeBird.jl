"""
    struct AtomisticPotential <: SingleComponentPotential{ManyBody}

Light-weight wrapper around anything that implements the AtomsCalculators interface.
The wrapped calculator must be able to return the potential energy using `AtomsCalculators.potential_energy(system, calc)`.
Units will be converted automatically.

"""
struct AtomisticPotential{C} <: SingleComponentPotential{ManyBody}
    calc::C
end
