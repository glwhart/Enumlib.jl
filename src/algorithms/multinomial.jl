# The multinomial-hash algorithm — Hart-Nelson-Forcade 2012.
#
# Hashes labelings of a fixed-multiplicity multiset into ranks in [0, C-1] where
# C = multinomial(n; a_1, ..., a_k). The crossing-out algorithm uses this hash
# to enumerate symmetry-inequivalent structures at fixed concentration in O(C)
# memory instead of O(k^n) — a 20-100× saving for typical use cases (Ag-Pt
# 15:17 in 32-cell: 5.7E8 candidates instead of 4.3E9 for unrestricted binary).
#
# The encoding is mixed-radix: for each color i = 1..k-1 (in order), compute
# the colex rank x_i of color i's positions among the still-unfilled slots,
# then combine via:
#     y = x_1 + C_1 * (x_2 + C_2 * (x_3 + ... + C_{k-2} * x_{k-1}))
# where C_i = binomial(n_remaining_i, a_i). Color k is determined by the rest.
#
# See research.md §4.3 for the paper's algorithm description.

"""
    multinomial_count(multiplicities::AbstractVector{<:Integer}) -> BigInt

Compute the multinomial coefficient `multinomial(n; a_1, ..., a_k)` exactly using the iterative-binomial identity:

    multinomial(a_1, ..., a_k) = ∏_{i=1..k} binomial(a_1 + ... + a_i, a_i)

Mathematically equivalent to `n! / ∏ a_i!`, but evaluates one binomial at a time so factors cancel as we go — no wasteful `n!` intermediate. Returns `BigInt` so the result is exact for arbitrary input (binary at n=70 already overflows `Int64`); the BigInt cost is ~µs per call, negligible since `multinomial_count` runs once per (supercell, concentration) pair during the enumeration resource check, never in an inner loop.

See `docs/notes/chunk6-review.md` for the full tradeoff analysis (why not `Combinatorics.multinomial` + try/catch, why not the factorial form, inner-loop overflow safety proof).

# Examples
```jldoctest
julia> multinomial_count([2, 2])   # binary, 2 of each in 4 positions: C(4,2) = 6
6

julia> multinomial_count([3, 5])   # binary 3:5 in n=8: C(8,3) = 56
56

julia> multinomial_count([2, 2, 2])   # ternary 2:2:2 in n=6: 6!/(2! 2! 2!) = 90
90
```
"""
function multinomial_count(multiplicities::AbstractVector{<:Integer})::BigInt
    s = BigInt(0)
    result = BigInt(1)
    for k in multiplicities
        s += k
        result *= binomial(s, BigInt(k))
    end
    return result
end

"""
    multinomial_hash(coloring::AbstractVector{<:Integer},
                     multiplicities::AbstractVector{<:Integer}) -> Int

Hash a coloring — a length-`n` vector with values in `0:k-1` and per-color counts matching `multiplicities` — to its rank in `[0, C-1]` where `C = multinomial(n; multiplicities)`. Implements the mixed-radix scheme from HF 2012 §3.1.

For each color `i = 1..k-1` (processed in order), this:
1. Identifies the positions where color `i-1` sits *among the still-unfilled slots*.
2. Computes the colex rank `x_i` of those positions within the unfilled slots.
3. Accumulates `y += x_i * P` where `P` is the running product of `C_j` for `j < i`.

Color `k-1` (the last) is determined by what's left, so we don't include it in the hash.

Assumes the coloring satisfies the multiplicity constraint. Behavior is undefined otherwise (caller's responsibility — `getUniqueColorings_multinomial` only generates valid colorings).

# Examples
The 6 colorings of `[2, 2]` (binary 2:2 in n=4) each get a distinct rank in `[0, 5]`:
```jldoctest
julia> multinomial_hash(Int8[0, 0, 1, 1], [2, 2])
0

julia> multinomial_hash(Int8[0, 1, 0, 1], [2, 2])
1

julia> multinomial_hash(Int8[1, 1, 0, 0], [2, 2])
5
```
"""
# Pascal table for the inner hash/unhash loops. Built once per call (or once
# per enumeration workspace). `binomial(m, j)` for the small n used here is
# cheap, but the crossing-out loop evaluates it millions of times.
function _multinomial_binom_table(n::Int)
    binom = zeros(Int, n + 1, n + 1)
    for m in 0:n
        binom[m + 1, 1] = 1
        for j in 1:m
            binom[m + 1, j + 1] = binom[m, j] + binom[m, j + 1]
        end
    end
    return binom
end

@inline _multinomial_C(binom, m, j) = (0 <= j <= m) ? binom[m + 1, j + 1] : 0

function multinomial_hash(coloring::AbstractVector{<:Integer},
                          multiplicities::AbstractVector{<:Integer})
    n = length(coloring)
    sum(multiplicities) == n ||
        throw(DimensionMismatch("sum(multiplicities) = $(sum(multiplicities)) ≠ length(coloring) = $n"))
    return _multinomial_hash(coloring, multiplicities, _multinomial_binom_table(n), falses(n))
end

function _multinomial_hash(coloring::AbstractVector{<:Integer},
                           multiplicities::AbstractVector{<:Integer},
                           binom::Matrix{Int}, filled::BitVector)
    n = length(coloring)
    k = length(multiplicities)
    y = 0
    P = 1                               # running product of C_j for j < i
    n_remaining = n
    fill!(filled, false)                # positions already assigned to colors 0..i-2

    # Process colors 0, 1, ..., k-2. Color k-1 is determined by what's left.
    @inbounds for i in 0:k-2
        a_i = multiplicities[i+1]       # 1-indexed multiplicities; 0-indexed colors
        if a_i == 0
            # No positions for this color; x_i = 0, C_i = 1 (degenerate). Skip.
            continue
        end

        # Compute x_i = colex rank of color i's positions among the unfilled slots.
        # Walk through the unfilled slots in order, numbering them 0, 1, 2, ...;
        # when we see a position whose color is i, accumulate its contribution to
        # the colex rank.
        x_i = 0
        slot_idx = 0      # 0-indexed position among unfilled slots
        m_i = 0           # number of color-i positions seen so far (1-indexed for colex)
        for pos in 1:n
            filled[pos] && continue
            if coloring[pos] == i
                m_i += 1
                x_i += _multinomial_C(binom, slot_idx, m_i)
                filled[pos] = true
            end
            slot_idx += 1
        end

        C_i = _multinomial_C(binom, n_remaining, a_i)
        y += x_i * P
        P *= C_i
        n_remaining -= a_i
    end
    return y
end

"""
    multinomial_unhash(idx::Integer, multiplicities::AbstractVector{<:Integer}) -> Vector{Int8}

Inverse of [`multinomial_hash`](@ref): given an index `idx ∈ [0, C-1]`, recover the unique coloring with the given multiplicities.

For each color `i = 0..k-2` in order, extracts `x_i = (idx_remaining ÷ P_so_far) mod C_i`, then maps `x_i` back to a set of `a_i` positions (within the still-unfilled slots) via inverse-colex. Color `k-1` fills whatever's left.

# Examples
Round-trip with [`multinomial_hash`](@ref) — every valid coloring maps to a unique rank and back:
```jldoctest
julia> c = Int8[1, 0, 1, 0]; mults = [2, 2];

julia> idx = multinomial_hash(c, mults)
4

julia> multinomial_unhash(idx, mults) == c
true

julia> multinomial_unhash(0, [2, 2])   # the lex-smallest coloring at this multiplicity
4-element Vector{Int8}:
 0
 0
 1
 1
```
"""
function multinomial_unhash(idx::Integer, multiplicities::AbstractVector{<:Integer})
    n = sum(multiplicities)
    coloring = Vector{Int8}(undef, n)
    filled = falses(n)
    slots = Vector{Int}(undef, n)
    return _multinomial_unhash!(coloring, idx, multiplicities,
                                _multinomial_binom_table(n), filled, slots)
end

function _multinomial_unhash!(coloring::AbstractVector{Int8}, idx::Integer,
                              multiplicities::AbstractVector{<:Integer},
                              binom::Matrix{Int}, filled::BitVector, slots::Vector{Int})
    n = length(coloring)
    k = length(multiplicities)
    fill!(coloring, Int8(k - 1))            # default-fill with last color
    fill!(filled, false)
    n_remaining = n
    idx_remaining = Int(idx)

    @inbounds for i in 0:k-2
        a_i = multiplicities[i+1]
        if a_i == 0
            continue
        end

        C_i = _multinomial_C(binom, n_remaining, a_i)
        # x_i is the rank of color-i's position-set within the unfilled slots.
        # Mixed-radix decode: x_i is the "innermost" remaining digit for this layer.
        x_remaining = idx_remaining % C_i
        idx_remaining = div(idx_remaining, C_i)

        n_unfilled = 0
        for pos in 1:n
            if !filled[pos]
                n_unfilled += 1
                slots[n_unfilled] = pos
            end
        end

        # Inverse colex: recover positions from the largest downwards. The next
        # search is bounded by the previous choice, and each candidate is a
        # table lookup rather than a fresh binomial.
        max_c = n_unfilled - 1
        for j in a_i:-1:1
            c = min(max_c, n_unfilled - 1)
            while c >= j && _multinomial_C(binom, c, j) > x_remaining
                c -= 1
            end
            coloring[slots[c + 1]] = Int8(i)
            filled[slots[c + 1]] = true
            x_remaining -= _multinomial_C(binom, c, j)
            max_c = c - 1
        end

        n_remaining -= a_i
    end
    return coloring
end

"""
    getUniqueColorings_multinomial(perm_group::AbstractVector,
                                   multiplicities::AbstractVector{<:Integer}) :: Vector{Vector{Int8}}

Symmetry-inequivalent colorings at fixed concentration. Crossing-out algorithm over the multinomial-hash space — the concentration-restricted analog of `getUniqueColorings(k, perm_group)` for the unrestricted case.

Iterates over all `C = multinomial(n; multiplicities)` valid colorings (each at its hash index), maintains a `BitVector(C)` "visited" mask, and when a coloring is the lex-smallest representative of its orbit under `perm_group`, keeps it and crosses out its orbit-mates.

Returns every canonical labeling — one per orbit. Super-periodic filtering is the caller's job; the algorithm itself has no notion of "pure translation" (that's a property of the supercell's translation subgroup, in the caller's scope). See `Enumlib._enumerate_per_concentration` for the post-filter step.

For typical concentration-restricted sizes (e.g. Ag-Pt at 15:17 in n=32 → C ≈ 5.7E8 → 71 MB bitmap), the bitmap fits in memory comfortably. For larger cases the bitmap won't fit in `typemax(Int)` and `enumerate(...)` redirects to the recursive-stabilizer tree. The enumeration resource check catches the overflow before allocation.
"""
function getUniqueColorings_multinomial(perm_group, multiplicities::AbstractVector{<:Integer})
    C = multinomial_count(multiplicities)
    C <= typemax(Int) ||
        throw(ArgumentError(
            "multinomial coefficient $(C) exceeds typemax(Int) — this enumeration " *
            "needs the recursive-stabilizer (Morgan 2017) algorithm, planned for chunk 8."))
    C_int = Int(C)

    n = sum(multiplicities)
    binom = _multinomial_binom_table(n)
    filled = falses(n)
    slots = Vector{Int}(undef, n)
    coloring = Vector{Int8}(undef, n)
    permuted = Vector{Int8}(undef, n)

    visited = trues(C_int)
    survivors = Vector{Int8}[]
    for idx in 0:C_int-1
        visited[idx + 1] || continue
        _multinomial_unhash!(coloring, idx, multiplicities, binom, filled, slots)
        push!(survivors, copy(coloring))

        # Cross out symmetry-equivalent labelings (including the labeling itself).
        for g in perm_group
            @inbounds for i in 1:n
                permuted[i] = coloring[g[i]]
            end
            j = _multinomial_hash(permuted, multiplicities, binom, filled)
            visited[j + 1] = false
        end
    end
    return survivors
end
