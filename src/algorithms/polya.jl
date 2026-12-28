# Pólya / Burnside orbit counting and the Möbius-corrected aperiodic count.
#
# Two layers:
#
# 1. Math primitives (`polya_count`, `cycle_structure`) — raw Burnside orbit
#    counts. Always include super-periodic orbits. The standard Pólya
#    enumeration theorem.
#
# 2. Aperiodic helper (`aperiodic_orbit_count`) — Möbius inversion over the
#    subgroup lattice of the supercell's translation subgroup T. Subtracts
#    super-periodic orbits to match `enumerate(...)`'s default-`false` count.
#
# Used by `count_inequivalent(...)` (in src/enumerate.jl) to give users an
# enumeration resource check (count without enumerating). See research.md §4.6,
# §5.2.1, §7.2.

"""
    module Polya

Pólya / Burnside math primitives used by Enumlib's [`Enumlib.count_inequivalent`](@ref). Independently usable for general group-action orbit counting.

Exports:
- `polya_count(perm_group, k_or_mults)` — Burnside-averaged orbit count.
- `cycle_structure(permutation)` — cycle lengths of a single permutation.
- `aperiodic_orbit_count(perm_group, T_factors, k_or_mults)` — Möbius-corrected primitive (aperiodic) orbit count.

See `research.md` §4.6 (Rosenbrock 2016) for the algorithm digest and `research.md` §5.2.1 for the super-periodicity policy that motivates the aperiodic variant.
"""
module Polya

using ..Enumlib: ParentLattice, Sites, Supercell, HNF, multinomial_count

export polya_count, cycle_structure, aperiodic_orbit_count

# Store for the subgroups H of a supercell's translation group T with μ(H) ≠ 0,
# each as (permutations of the supercell positions, μ(H)), keyed by
# (SNF diagonal, n_D). They depend on nothing else, and a volume range has far
# fewer distinct SNF diagonals than supercells (24 among the 271 FCC supercells
# of volumes 1–16), so `count_inequivalent` passes one store through all of its
# supercells via the `subgroup_cache` keyword of `aperiodic_orbit_count`. Without
# that keyword each call starts an empty one.
const SubgroupCache = Dict{Tuple{NTuple{3,Int}, Int}, Vector{Tuple{Vector{Vector{Int}}, Int}}}

# Fixed-count reuse contributed by Andrew Cakebread <acakebread@massivehadron.com>
# https://github.com/acakebread/Permuradix
#
# With uniform labels the polynomial coefficient depends only on the target
# multiplicities and the multiset of orbit sizes. Keep a separate table per
# target, copying the caller's vector so subsequent edits cannot change a key.
# Restricted labels also depend on orbit membership and never use this cache.
const FixedCountCache = Dict{Vector{Int}, Dict{Vector{Int}, BigInt}}

function _fixed_counts(cache::FixedCountCache, multiplicities)
    return get!(Dict{Vector{Int}, BigInt}, cache, collect(Int, multiplicities))
end

# Both callers supply freshly allocated, descending sizes. Never mutate a key.
function _fixed_count(counts, sizes, multiplicities)
    return get!(counts, sizes) do
        if !isempty(sizes)
            # An orbit must fit wholly in one color. When all orbits have
            # size d (including d = 1 for the identity), assign the orbits
            # themselves by a single multinomial instead of building a DP.
            d = first(sizes)
            d > maximum(multiplicities) && return BigInt(0)
            if d == last(sizes)
                d == 1 && return multinomial_count(multiplicities)
                all(a -> a % d == 0, multiplicities) || return BigInt(0)
                return multinomial_count(multiplicities .÷ d)
            end
        end
        _fixed_colorings_at_concentration(sizes, multiplicities)
    end
end

"""
    cycle_structure(perm) -> Vector{Int}

Cycle-length multiset of a permutation, sorted descending.

# Examples
```jldoctest
julia> cycle_structure([2, 1, 4, 3, 5])    # cycles (1 2)(3 4)(5)
3-element Vector{Int64}:
 2
 2
 1

julia> cycle_structure([2, 3, 4, 1])       # cycles (1 2 3 4) — one 4-cycle
1-element Vector{Int64}:
 4
```
"""
function cycle_structure(perm::AbstractVector{<:Integer})::Vector{Int}
    n = length(perm)
    visited = falses(n)
    lengths = Int[]
    for i in 1:n
        visited[i] && continue
        len = 0
        j = i
        while !visited[j]
            visited[j] = true
            j = perm[j]
            len += 1
        end
        push!(lengths, len)
    end
    sort!(lengths, rev = true)
    return lengths
end

"""
    polya_count(perm_group, k::Integer) -> BigInt

Burnside-averaged count of orbits of `k`-colorings under `perm_group` — the raw orbit count, including super-periodic orbits. For each `ρ ∈ perm_group` with `c(ρ)` cycles, fix(ρ) = `k^c(ρ)`; orbit count = `(1/|G|) Σ_ρ k^c(ρ)`.

Returns `BigInt`. Cost: O(|G| · n). Throws `ArgumentError` if the Burnside sum is not an exact multiple of `length(perm_group)`, which happens only when `perm_group` is not a group.

The aperiodic version is [`aperiodic_orbit_count`](@ref).

# Examples
Cyclic `C_4` on 4 positions (the rotations of a 1×1×4 supercell), binary colorings (`k = 2`):
Burnside sum is `(2^4 + 2^1 + 2^2 + 2^1) / 4 = 24 / 4 = 6`.
```jldoctest
julia> c4 = [[1,2,3,4], [2,3,4,1], [3,4,1,2], [4,1,2,3]];

julia> polya_count(c4, 2)
6
```
The 6 orbits are: `{AAAA}`, `{BBBB}`, `{AAAB-rotation}`, `{ABBB-rotation}`, `{AABB-rotation}` (period 4), and `{ABAB, BABA}` (period 2).
"""
function polya_count(perm_group, k::Integer)::BigInt
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    total = BigInt(0)
    for perm in perm_group
        c = _num_cycles(perm)
        total += BigInt(k)^c
    end
    return _burnside_average(total, length(perm_group))
end

"""
    polya_count(perm_group, multiplicities::AbstractVector{<:Integer}) -> BigInt

Burnside-averaged orbit count at fixed multiplicities. For each `ρ` with cycle lengths `[c_1, ..., c_t]`, the number of fixed colorings is the coefficient of `x_1^{a_1}⋯x_k^{a_k}` in `∏_j (x_1^{c_j} + ⋯ + x_k^{c_j})` (HF 2012 §A.2). Computed via dynamic programming over partial-multiplicity states.

For equal cycle lengths the coefficient is a single multinomial when all targets
are divisible by the cycle length and zero otherwise. The general case takes
O(t · ∏(a_i + 1) · k) per distinct cycle structure. The optional keyword
`fixed_cache = Polya.FixedCountCache()` allows reuse across groups.

Throws `ArgumentError` if the Burnside sum is not an exact multiple of `length(perm_group)`, which happens only when `perm_group` is not a group.

# Examples
Cyclic `C_4` with multiplicities `[2, 2]` (2 of each species in 4 positions). Hand-verifiable: 6 raw colorings (`C(4, 2)`) group into 2 orbits — `{AABB, ABBA, BBAA, BAAB}` (period 4) and `{ABAB, BABA}` (period 2).
```jldoctest
julia> c4 = [[1,2,3,4], [2,3,4,1], [3,4,1,2], [4,1,2,3]];

julia> polya_count(c4, [2, 2])
2
```
"""
function polya_count(perm_group, multiplicities::AbstractVector{<:Integer};
                     fixed_cache::FixedCountCache = FixedCountCache())::BigInt
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    n_total = sum(multiplicities)
    for perm in perm_group
        length(perm) == n_total ||
            throw(DimensionMismatch(
                "permutation length $(length(perm)) ≠ sum(multiplicities) = $n_total"))
    end
    counts = _fixed_counts(fixed_cache, multiplicities)
    total = BigInt(0)
    for perm in perm_group
        total += _fixed_count(counts, cycle_structure(perm), multiplicities)
    end
    return _burnside_average(total, length(perm_group))
end

"""
    aperiodic_orbit_count(perm_group, snf_diagonal, k_or_mults) -> BigInt

Aperiodic orbit count — orbits whose stabilizer in the supercell's translation subgroup `T` is trivial. Matches `length(enumerate(...; include_superperiodic = false))` per supercell. Throws `ArgumentError` if the Burnside sum is not an exact multiple of `length(perm_group)`, which happens only when `perm_group` is not a group.

`snf_diagonal` is a 3-tuple `(d_1, d_2, d_3)` from the supercell HNF's Smith Normal Form, with `d_1 | d_2 | d_3` (so `T = Z/d_1 × Z/d_2 × Z/d_3` and `|T| = d_1·d_2·d_3 = n`). `k_or_mults` is either an `Integer` (unrestricted, k colors) or `AbstractVector{<:Integer}` (fixed multiplicities).

Burnside on the aperiodic-labeling subspace, with the per-permutation count expanded by Möbius inversion over the subgroup lattice of `T`:

    N_aperiodic = (1/|G|) · Σ_{g ∈ G} Σ_{H ⊆ T} μ_T(H) · |fix(g) ∩ fix(H)|

where `|fix(g) ∩ fix(H)|` is the number of labelings fixed by both `g` and every element of `H` — equivalently, labelings constant on each joint orbit of `{g} ∪ H_perms` acting on supercell positions. For unrestricted k-colorings this is `k^(num joint orbits)`; for fixed multiplicities it's the polynomial-coefficient dynamic program on the joint-orbit partition.

This formulation is correct for non-normal H (subgroups of T need not be normal in G — e.g., for SNF `(1, 2, 2)` where `T = Z/2 × Z/2` is non-cyclic). Earlier sketches assumed H-normality and gave wrong counts on non-cyclic T.

At typical supercell sizes (|T| ≤ ~32), subgroup enumeration is cheap; the inner per-(g, H) joint-orbit computation is `O(n + |H|)` via union-find.

The optional keyword `subgroup_cache` takes a `Polya.SubgroupCache()` to reuse across calls: supercells with the same SNF diagonal share the subgroups of `T`, so a caller counting many supercells (as `count_inequivalent` does) computes them once per diagonal.

For fixed multiplicities and uniform labels, `fixed_cache = Polya.FixedCountCache()`
also reuses polynomial coefficients for equal multisets of joint-orbit sizes.

# Examples
Same cyclic `C_4` case as [`polya_count`](@ref), showing the aperiodic-vs-raw contrast. The SNF diagonal `(1, 1, 4)` says `T = Z/4` (the 1×1×4 supercell's translation subgroup).

Unrestricted binary (k=2): `polya_count` gives 6 orbits total; aperiodic count drops the 1-cycle orbits `{AAAA}`, `{BBBB}` and the period-2 orbit `{ABAB, BABA}`, leaving 3 period-4 orbits.
```jldoctest
julia> c4 = [[1,2,3,4], [2,3,4,1], [3,4,1,2], [4,1,2,3]];

julia> aperiodic_orbit_count(c4, (1, 1, 4), 2)
3
```

Fixed-multiplicity `[2, 2]`: `polya_count` gives 2 orbits; aperiodic drops the period-2 `{ABAB, BABA}`, leaving 1 period-4 orbit `{AABB, ABBA, BBAA, BAAB}`.
```jldoctest
julia> c4 = [[1,2,3,4], [2,3,4,1], [3,4,1,2], [4,1,2,3]];

julia> aperiodic_orbit_count(c4, (1, 1, 4), [2, 2])
1
```
"""
function aperiodic_orbit_count(perm_group, snf_diagonal::NTuple{3,Int}, k::Integer;
                               subgroup_cache::SubgroupCache = SubgroupCache())::BigInt
    return _aperiodic_orbit_count_impl(perm_group, snf_diagonal,
                                       subgroup_cache) do roots, n_orbits
        # Unrestricted k-coloring fixed-count: k^(num joint orbits).
        BigInt(k)^n_orbits
    end
end

function aperiodic_orbit_count(perm_group, snf_diagonal::NTuple{3,Int},
                               multiplicities::AbstractVector{<:Integer};
                               subgroup_cache::SubgroupCache = SubgroupCache(),
                               fixed_cache::FixedCountCache = FixedCountCache())::BigInt
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    nT = prod(snf_diagonal)
    n_D, rem = divrem(length(perm_group[1]), nT)
    rem == 0 && n_D >= 1 ||
        throw(DimensionMismatch(
            "permutation length $(length(perm_group[1])) is not a multiple of " *
            "prod(snf_diagonal) = $nT"))
    n_total = n_D * nT
    sum_m = sum(multiplicities)
    sum_m == n_total ||
        throw(DimensionMismatch(
            "sum(multiplicities) = $sum_m ≠ n_D · prod(snf_diagonal) = $n_total " *
            "(n_D = $n_D inferred from permutation length)"))
    counts = _fixed_counts(fixed_cache, multiplicities)
    return _aperiodic_orbit_count_impl(perm_group, snf_diagonal,
                                       subgroup_cache) do roots, n_orbits
        sizes = sort!(_orbit_sizes(roots, n_orbits), rev = true)
        _fixed_count(counts, sizes, multiplicities)
    end
end

"""
    polya_count(perm_group, allowed_labels::AbstractVector{BitSet}) -> BigInt
    polya_count(perm_group, allowed_labels::AbstractVector{BitSet}, multiplicities) -> BigInt

Burnside-averaged orbit count for **label-restricted** positions. `allowed_labels[p]` is the
set of labels (0-based, as in `Enumlib.Site`) permitted at supercell position `p`. Throws `ArgumentError` if the Burnside sum is not an exact multiple of `length(perm_group)`, which happens only when `perm_group` is not a group.

A coloring fixed by `ρ` is constant on each cycle of `ρ`, so a cycle can only carry a label
allowed at *every* position it visits: fix(ρ) = `∏_cycles |⋂ allowed_labels|`, and `0` when
some cycle's intersection is empty. With a uniform `allowed_labels` this reproduces the
scalar-`k` method exactly.

This is the count that matches `length(enumerate(...))` whenever `Sites` are heterogeneous —
zinc-blende, half/full-Heusler, perovskite, or any site pinned to one species. The scalar-`k`
method assumes every position may take any of the `k` labels, and overcounts by orders of
magnitude when that is false.
"""
function polya_count(perm_group, allowed_labels::AbstractVector{BitSet})::BigInt
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    _check_allowed_length(perm_group, allowed_labels)
    total = BigInt(0)
    for perm in perm_group
        total += _fixed_colorings_restricted(_cycle_members(perm), allowed_labels)
    end
    return _burnside_average(total, length(perm_group))
end

function polya_count(perm_group, allowed_labels::AbstractVector{BitSet},
                     multiplicities::AbstractVector{<:Integer})::BigInt
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    _check_allowed_length(perm_group, allowed_labels)
    total = BigInt(0)
    for perm in perm_group
        total += _fixed_colorings_at_concentration(_cycle_members(perm), allowed_labels,
                                                  multiplicities)
    end
    return _burnside_average(total, length(perm_group))
end

"""
    aperiodic_orbit_count(perm_group, snf_diagonal, allowed_labels::AbstractVector{BitSet}) -> BigInt
    aperiodic_orbit_count(perm_group, snf_diagonal, allowed_labels::AbstractVector{BitSet}, multiplicities) -> BigInt

Label-restricted counterpart of [`aperiodic_orbit_count`](@ref). Identical Möbius inversion
over the subgroup lattice of `T`; the per-`(g, H)` fixed-count intersects `allowed_labels`
across each joint orbit instead of assuming all `k` labels everywhere. Throws `ArgumentError` if the Burnside sum is not an exact multiple of `length(perm_group)`, which happens only when `perm_group` is not a group.

Use these whenever the `Sites` are heterogeneous — see the restricted [`polya_count`](@ref).
"""
function aperiodic_orbit_count(perm_group, snf_diagonal::NTuple{3,Int},
                               allowed_labels::AbstractVector{BitSet};
                               subgroup_cache::SubgroupCache = SubgroupCache())::BigInt
    _check_allowed_length(perm_group, allowed_labels)
    return _aperiodic_orbit_count_impl(perm_group, snf_diagonal,
                                       subgroup_cache) do roots, n_orbits
        _fixed_colorings_restricted(_orbit_members(roots), allowed_labels)
    end
end

function aperiodic_orbit_count(perm_group, snf_diagonal::NTuple{3,Int},
                               allowed_labels::AbstractVector{BitSet},
                               multiplicities::AbstractVector{<:Integer};
                               subgroup_cache::SubgroupCache = SubgroupCache())::BigInt
    _check_allowed_length(perm_group, allowed_labels)
    return _aperiodic_orbit_count_impl(perm_group, snf_diagonal,
                                       subgroup_cache) do roots, n_orbits
        _fixed_colorings_at_concentration(_orbit_members(roots), allowed_labels,
                                          multiplicities)
    end
end

# ------------------------------------------------------------------------------
# Internal helpers

# Burnside's lemma: the sum of fixed-coloring counts over a group is an exact multiple of the
# group order. A nonzero remainder means the input is not a group (for example, several groups
# concatenated, or a list with a missing or duplicated element), so raise instead of rounding.
function _burnside_average(total::BigInt, order::Integer)::BigInt
    q, r = divrem(total, order)
    r == 0 || throw(ArgumentError(
        "Burnside sum $total is not divisible by the group order $order; " *
        "perm_group is not a group (check for missing, duplicated or concatenated operations)"))
    return q
end
# ------------------------------------------------------------------------------

# Number of cycles in a permutation.
function _num_cycles(perm::AbstractVector{<:Integer})::Int
    n = length(perm)
    visited = falses(n)
    count = 0
    for i in 1:n
        visited[i] && continue
        count += 1
        j = i
        while !visited[j]
            visited[j] = true
            j = perm[j]
        end
    end
    return count
end

# Coefficient of x_1^{a_1}⋯x_k^{a_k} in ∏_j (x_1^{c_j} + ⋯ + x_k^{c_j}).
#
# DP: state = partial-multiplicity vector; after processing cycle j we have the
# coefficient of each reachable monomial. Transition: for cycle j of length c_j,
# for each color i, add c_j to the i'th coordinate. Drop paths where any
# coordinate exceeds the target.
#
# Storage: dense Array{BigInt, k}. Trip-wire — memory grows as ∏(a_i + 1):
# 1 MB at k=5 with all a_i=10; 100 MB at k=6 with all a_i=13.
function _fixed_colorings_at_concentration(cycle_lengths::AbstractVector{<:Integer},
                                           multiplicities::AbstractVector{<:Integer})::BigInt
    k = length(multiplicities)
    k == 0 && return BigInt(1)
    dims = ntuple(i -> multiplicities[i] + 1, k)
    state = zeros(BigInt, dims...)
    state[ntuple(_ -> 1, k)...] = BigInt(1)    # the (0,0,...,0) partial state
    for c in cycle_lengths
        new_state = zeros(BigInt, dims...)
        for I in CartesianIndices(state)
            count = state[I]
            iszero(count) && continue
            for color in 1:k
                new_idx = I[color] + c          # 1-indexed
                new_idx > multiplicities[color] + 1 && continue
                J = CartesianIndex(ntuple(j -> j == color ? new_idx : I[j], k))
                new_state[J] += count
            end
        end
        state = new_state
    end
    return state[ntuple(i -> multiplicities[i] + 1, k)...]
end

# Cycles of one permutation as member-position lists — the `_orbit_members` shape
# for a single permutation with no extra subgroup.
function _cycle_members(perm::AbstractVector{<:Integer})::Vector{Vector{Int}}
    n = length(perm)
    visited = falses(n)
    cycles = Vector{Vector{Int}}()
    for i in 1:n
        visited[i] && continue
        cyc = Int[]
        j = i
        while !visited[j]
            visited[j] = true
            push!(cyc, j)
            j = perm[j]
        end
        push!(cycles, cyc)
    end
    return cycles
end

# Labels usable by an entire orbit: intersection of its positions' allowed sets.
# A fixed coloring is constant on the orbit, so it must be legal at every member.
function _orbit_allowed(orbit::AbstractVector{Int},
                        allowed_labels::AbstractVector{BitSet})::BitSet
    acc = copy(allowed_labels[orbit[1]])
    for idx in 2:length(orbit)
        intersect!(acc, allowed_labels[orbit[idx]])
        isempty(acc) && break
    end
    return acc
end

# Restricted fixed-count with no concentration constraint: ∏_orbits |⋂ allowed|.
function _fixed_colorings_restricted(orbits,
                                     allowed_labels::AbstractVector{BitSet})::BigInt
    acc = BigInt(1)
    for o in orbits
        m = length(_orbit_allowed(o, allowed_labels))
        m == 0 && return BigInt(0)
        acc *= m
    end
    return acc
end

# Restricted fixed-count at fixed multiplicities: the same DP as the unrestricted
# method, except each orbit may only take labels allowed at all of its positions.
function _fixed_colorings_at_concentration(orbits::AbstractVector{<:AbstractVector{Int}},
                                           allowed_labels::AbstractVector{BitSet},
                                           multiplicities::AbstractVector{<:Integer})::BigInt
    k = length(multiplicities)
    k == 0 && return BigInt(1)
    dims = ntuple(i -> multiplicities[i] + 1, k)
    state = zeros(BigInt, dims...)
    state[ntuple(_ -> 1, k)...] = BigInt(1)
    for o in orbits
        allow = _orbit_allowed(o, allowed_labels)
        isempty(allow) && return BigInt(0)
        c = length(o)
        new_state = zeros(BigInt, dims...)
        for I in CartesianIndices(state)
            count = state[I]
            iszero(count) && continue
            for label in allow
                color = label + 1              # allowed_labels are 0-based
                (1 <= color <= k) || continue
                new_idx = I[color] + c
                new_idx > multiplicities[color] + 1 && continue
                J = CartesianIndex(ntuple(j -> j == color ? new_idx : I[j], k))
                new_state[J] += count
            end
        end
        state = new_state
    end
    return state[ntuple(i -> multiplicities[i] + 1, k)...]
end

# allowed_labels must cover exactly the permutation domain.
function _check_allowed_length(perm_group, allowed_labels::AbstractVector{BitSet})
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    L = length(first(perm_group))
    length(allowed_labels) == L ||
        throw(DimensionMismatch(
            "length(allowed_labels) = $(length(allowed_labels)) ≠ permutation length $L"))
    return nothing
end

# Pre-materialize each subgroup H as a list of permutations on n_total = n_D·|T|
# positions. For multilattice (n_D > 1), translations act identically on each
# dset block: dset positions don't move under a pure translation, so the
# n_T-position perm is block-replicated with offsets (i-1)·nT. This mirrors the
# layout in `getPermG(h, fixingOps, parent)` where rotations combine with
# translations as `iR[full_iT]` with `full_iT = vcat((iT .+ (i-1)*n for i in 1:n_D)...)`.
function _translation_subgroups!(cache::SubgroupCache, snf_diagonal::NTuple{3,Int}, n_D::Int)
    return get!(cache, (snf_diagonal, n_D)) do
        [(_translation_perms(snf_diagonal, H, n_D), mu)
         for (H, mu) in _subgroups_with_mobius(snf_diagonal) if mu != 0]
    end
end

# Driver. Walks (g, H) pairs and sums μ_T(H) · |fix(g) ∩ fix(H)|. The closure
# `fix_count(roots, n_orbits)` returns the labeling-fixed-count given the
# joint-orbit partition (`roots[i]` is the representative position of i's
# orbit; see `_joint_orbit_roots!`): `k^n_orbits` for unrestricted,
# polynomial-DP for fixed-multiplicity, and the allowed_labels-intersection
# variants when sites are label-restricted.
function _aperiodic_orbit_count_impl(fix_count::Function, perm_group,
                                     snf_diagonal::NTuple{3,Int},
                                     cache::SubgroupCache)::BigInt
    isempty(perm_group) && throw(ArgumentError("perm_group must be non-empty"))
    nT = prod(snf_diagonal)
    L = length(perm_group[1])
    n_D, rem = divrem(L, nT)
    (rem == 0 && n_D >= 1) ||
        throw(DimensionMismatch(
            "permutation length $L is not a multiple of " *
            "prod(snf_diagonal) = $nT"))

    subgroups = _translation_subgroups!(cache, snf_diagonal, n_D)
    total_sum = BigInt(0)
    roots = Vector{Int}(undef, L)
    for g in perm_group
        for (H_perms, mu) in subgroups
            n_orbits = _joint_orbit_roots!(roots, g, H_perms)
            total_sum += mu * fix_count(roots, n_orbits)
        end
    end
    return _burnside_average(total_sum, length(perm_group))
end

# Subgroups of T = Z/d_1 × Z/d_2 × Z/d_3 with their Möbius coefficients
# μ({0}, H) on the subgroup lattice of T.
#
# A subgroup H is given by a set of generators (each a triple in Z/d_1 × Z/d_2 ×
# Z/d_3), but we want a canonical representation. Strategy: enumerate H by its
# "elements" (every H-element is a 3-tuple modulo (d_1, d_2, d_3)). For our
# v0.2 sizes (|T| ≤ ~32), brute-force enumeration of subsets-that-form-subgroups
# is trivially fast.
#
# Möbius computation: build the subgroup poset, then compute μ via the standard
# recurrence μ({0}, {0}) = 1; μ({0}, H) = -Σ_{K ⊊ H} μ({0}, K).
#
# Returns Vector{Tuple{Set{NTuple{3,Int}}, Int}} where each entry is (H as a
# set of elements, Möbius coefficient).
function _subgroups_with_mobius(snf_diagonal::NTuple{3,Int})
    d1, d2, d3 = snf_diagonal
    T_elements = [(i, j, k) for i in 0:d1-1, j in 0:d2-1, k in 0:d3-1] |> vec

    # Enumerate all subgroups by a saturating-closure walk: start from a candidate
    # generator set, close under addition, that's a subgroup. Two candidate sets
    # produce the same subgroup if they generate the same closure; deduplicate.
    subgroup_set = Set{Set{NTuple{3,Int}}}()
    push!(subgroup_set, Set([(0, 0, 0)]))         # trivial subgroup
    for elt in T_elements
        elt == (0, 0, 0) && continue
        # Cyclic subgroup generated by elt.
        cyclic = _cyclic_subgroup(elt, snf_diagonal)
        push!(subgroup_set, cyclic)
    end
    # Close under pairwise span: for each pair of subgroups already found, their
    # span is also a subgroup. Iterate to fixpoint.
    while true
        added = false
        for H in collect(subgroup_set), K in collect(subgroup_set)
            spanned = _span(H, K, snf_diagonal)
            if !(spanned in subgroup_set)
                push!(subgroup_set, spanned)
                added = true
            end
        end
        added || break
    end

    # Order subgroups for Möbius: process from smallest to largest.
    subgroups = sort(collect(subgroup_set); by = length)

    # Möbius computation: μ({0}, H) = δ_{H,{0}} - Σ_{K ⊊ H} μ({0}, K).
    mu = Dict{Set{NTuple{3,Int}}, Int}()
    for H in subgroups
        if length(H) == 1
            mu[H] = 1
        else
            total = 0
            for K in subgroups
                length(K) >= length(H) && break
                issubset(K, H) || continue
                total += mu[K]
            end
            mu[H] = -total
        end
    end

    return [(H, mu[H]) for H in subgroups]
end

# Cyclic subgroup generated by `elt` in T = Z/d_1 × Z/d_2 × Z/d_3.
function _cyclic_subgroup(elt::NTuple{3,Int}, snf_diagonal::NTuple{3,Int})
    d1, d2, d3 = snf_diagonal
    H = Set{NTuple{3,Int}}()
    cur = (0, 0, 0)
    while true
        push!(H, cur)
        cur = (mod(cur[1] + elt[1], d1),
               mod(cur[2] + elt[2], d2),
               mod(cur[3] + elt[3], d3))
        cur in H && break
    end
    return H
end

# Subgroup spanned by H ∪ K under the abelian group operation.
function _span(H::Set{NTuple{3,Int}}, K::Set{NTuple{3,Int}}, snf_diagonal::NTuple{3,Int})
    d1, d2, d3 = snf_diagonal
    spanned = Set{NTuple{3,Int}}()
    for h in H, k in K
        push!(spanned, (mod(h[1] + k[1], d1),
                        mod(h[2] + k[2], d2),
                        mod(h[3] + k[3], d3)))
    end
    # Close under addition until fixpoint.
    while true
        added = false
        elements = collect(spanned)
        for x in elements, y in elements
            sum_xy = (mod(x[1] + y[1], d1),
                      mod(x[2] + y[2], d2),
                      mod(x[3] + y[3], d3))
            if !(sum_xy in spanned)
                push!(spanned, sum_xy)
                added = true
            end
        end
        added || break
    end
    return spanned
end

# Materialize a subgroup H of T = Z/d_1 × Z/d_2 × Z/d_3 as a list of permutations
# on n_total = n_D · d_1·d_2·d_3 positions. Each h = (a, b, c) ∈ H induces the
# permutation "shift position (i, j, k) → ((i+a) mod d_1, (j+b) mod d_2,
# (k+c) mod d_3)" within each dset block. Translations are pure lattice shifts
# and do not move atoms between dsets, so each dset block gets the same shift.
#
# Position layout matches the parent-aware `getPermG`'s: dset-block ordering,
# `flat_idx(dset_i, g_idx) = (dset_i - 1) · n + g_idx`, where the cell-index
# part is `i·(d_2·d_3) + j·d_3 + k + 1` with i changing slowest, k fastest.
# The identity element (0,0,0) is included (it's `1:n_total` and is harmless
# under union-find — adding a no-op to the joint).
function _translation_perms(snf_diagonal::NTuple{3,Int},
                            H::Set{NTuple{3,Int}}, n_D::Int = 1)
    d1, d2, d3 = snf_diagonal
    n = d1 * d2 * d3
    n_total = n_D * n
    factor = (d2 * d3, d3, 1)

    perms = Vector{Vector{Int}}()
    for h in H
        perm = Vector{Int}(undef, n_total)
        # Per-cell perm on n positions, then replicated per dset block.
        for dset in 1:n_D
            offset = (dset - 1) * n
            idx = 0
            for i in 0:d1-1, j in 0:d2-1, k in 0:d3-1
                idx += 1
                ni = mod(i + h[1], d1)
                nj = mod(j + h[2], d2)
                nk = mod(k + h[3], d3)
                new_idx = ni * factor[1] + nj * factor[2] + nk * factor[3] + 1
                perm[offset + idx] = offset + new_idx
            end
        end
        push!(perms, perm)
    end
    return perms
end

# Joint-orbit partition of `{g} ∪ H_perms` acting on the positions 1:length(roots).
#
# A labeling is fixed by every element of this set iff it's constant on each
# joint orbit. So this partition is the "cycle structure" used by both the
# unrestricted (k^orbits) and fixed-multiplicity (polynomial-coefficient DP)
# fixed-count formulas.
#
# Implementation: union-find in the caller's buffer `roots`, so no per-call
# allocation. Each position starts as its own orbit; for each perm `p` (g and
# every H-perm) and each i, merge the orbits of i and p[i]. On return
# `roots[i]` is the representative position of i's orbit, and the function
# returns the number of orbits. The unrestricted count needs only that number;
# `_orbit_sizes` and `_orbit_members` recover the rest when it is needed.
function _joint_orbit_roots!(roots::Vector{Int}, g::AbstractVector{<:Integer},
                             H_perms::AbstractVector)
    n = length(roots)
    for i in 1:n
        roots[i] = i
    end
    n_orbits = n
    n_orbits -= _merge_orbits!(roots, g)
    for p in H_perms
        n_orbits -= _merge_orbits!(roots, p)
    end
    # Point every position straight at its representative.
    for i in 1:n
        roots[i] = _find_root!(roots, i)
    end
    return n_orbits
end

# Merge the orbit of i with that of p[i] for every i; return the number of merges.
function _merge_orbits!(roots::Vector{Int}, p::AbstractVector{<:Integer})
    merges = 0
    @inbounds for i in eachindex(roots)
        a = _find_root!(roots, i)
        b = _find_root!(roots, p[i])
        if a != b
            roots[a] = b
            merges += 1
        end
    end
    return merges
end

# Representative of i's orbit, halving the path to it on the way up.
function _find_root!(roots::Vector{Int}, i::Integer)
    @inbounds while roots[i] != i
        roots[i] = roots[roots[i]]
        i = roots[i]
    end
    return i
end

# Orbit sizes from a finished `roots` (any order; the fixed counts don't depend on it).
function _orbit_sizes(roots::Vector{Int}, n_orbits::Int)
    size_at = zeros(Int, length(roots))
    for r in roots
        size_at[r] += 1
    end
    sizes = Vector{Int}(undef, n_orbits)
    j = 0
    for s in size_at
        s == 0 && continue
        sizes[j += 1] = s
    end
    return sizes
end

# Orbits as member-position lists, from a finished `roots`. Membership (not just
# sizes) is what the restricted-label fixed-counts need: a joint orbit's usable
# labels are the intersection of its positions' allowed_labels.
function _orbit_members(roots::Vector{Int})
    slot = zeros(Int, length(roots))     # slot[r] = index in `members` of root r's orbit
    members = Vector{Vector{Int}}()
    for (i, r) in enumerate(roots)
        if slot[r] == 0
            push!(members, Int[])
            slot[r] = length(members)
        end
        push!(members[slot[r]], i)
    end
    return members
end

end  # module Polya
