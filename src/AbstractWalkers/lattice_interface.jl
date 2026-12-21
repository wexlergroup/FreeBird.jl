"""
    n_occupied(lattice::AtomicLattice, c::Int=1) -> Int

Number of occupied sites in component `c`.
"""
n_occupied(lattice::AtomicLattice, c::Int=1) = sum(lattice.components[c])

"""
    is_occupied(lattice::AtomicLattice, i::Int, c::Int=1) -> Bool

Whether site `i` of component `c` is occupied.
"""
is_occupied(lattice::AtomicLattice, i::Int, c::Int=1) = lattice.components[c][i]

"""
    occupied_indices(lattice::AtomicLattice, c::Int=1) -> Vector{Int}

Indices of the occupied sites in component `c`.
"""
occupied_indices(lattice::AtomicLattice, c::Int=1) = findall(lattice.components[c])

"""
    set_occupied!(lattice::AtomicLattice, i::Int, v::Bool, c::Int=1) -> lattice

Set the occupancy of site `i` in component `c`, returning the lattice.
Setting `v=true` removes any other species at that site, so each site holds
at most one adsorbate.
"""
function set_occupied!(lattice::AtomicLattice, i::Int, v::Bool, c::Int=1)
    checkbounds(lattice.components, c)
    checkbounds(lattice.components[c], i)
    if v
        for component in lattice.components
            component[i] = false
        end
    end
    lattice.components[c][i] = v
    return lattice
end

"""
    swap_sites!(lattice::AtomicLattice, a::Int, b::Int) -> lattice

Exchange the occupancy of sites `a` and `b`, across every component.
"""
function swap_sites!(lattice::AtomicLattice, a::Int, b::Int)
    checkbounds(lattice.components[1], a)
    checkbounds(lattice.components[1], b)
    a == b && return lattice
    all(component[a] == component[b] for component in lattice.components) &&
        return lattice
    for component in lattice.components
        component[a], component[b] = component[b], component[a]
    end
    return lattice
end
