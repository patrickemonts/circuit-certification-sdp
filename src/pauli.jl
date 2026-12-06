# Pauli strings on up to 64 qubits, stored as symplectic bit masks.
#
# Site k (1-based) is bit k-1. Single-site codes: 0 = I, 1 = X, 2 = Y, 3 = Z,
# with (x, z) bits I = (0,0), X = (1,0), Y = (1,1), Z = (0,1).

struct Pauli
    x::UInt64
    z::UInt64
end

const IDENTITY = Pauli(0, 0)

Base.isless(a::Pauli, b::Pauli) = (a.x, a.z) < (b.x, b.z)

@inline support_mask(p::Pauli) = p.x | p.z
weight(p::Pauli) = count_ones(support_mask(p))

"""Sorted list of sites on which `p` acts non-trivially."""
function sites(p::Pauli)
    m = support_mask(p)
    out = Int[]
    while m != 0
        push!(out, trailing_zeros(m) + 1)
        m &= m - 1
    end
    return out
end

"""Distance between the first and last site of `p` (0 for weight ≤ 1)."""
function diameter(p::Pauli)
    m = support_mask(p)
    m == 0 && return 0
    return (64 - leading_zeros(m)) - (trailing_zeros(m) + 1)
end

@inline function code(p::Pauli, i::Int)
    xb = (p.x >> (i - 1)) & 0x1
    zb = (p.z >> (i - 1)) & 0x1
    return xb == 1 ? (zb == 1 ? 2 : 1) : (zb == 1 ? 3 : 0)
end

@inline function setcode(p::Pauli, i::Int, c::Integer)
    bit = UInt64(1) << (i - 1)
    xb = (c == 1 || c == 2) ? bit : UInt64(0)
    zb = (c == 2 || c == 3) ? bit : UInt64(0)
    return Pauli((p.x & ~bit) | xb, (p.z & ~bit) | zb)
end

const LETTERS = ('I', 'X', 'Y', 'Z')
letter_code(c::Char) = findfirst(==(uppercase(c)), LETTERS) - 1

"""
    pauli(i => 'Z', j => 'X', ...)

Pauli string with the given letters on the given sites.
"""
function pauli(pairs::Pair{Int,Char}...)
    p = IDENTITY
    for (i, c) in pairs
        p = setcode(p, i, letter_code(c))
    end
    return p
end

"""Pauli string from a dense label such as \"XIZY\" (site 1 first)."""
pauli(s::AbstractString) = foldl((p, (i, c)) -> setcode(p, i, letter_code(c)), enumerate(s); init = IDENTITY)

function label(p::Pauli, N::Int)
    return join(LETTERS[code(p, i)+1] for i in 1:N)
end

function Base.show(io::IO, p::Pauli)
    s = sites(p)
    isempty(s) && return print(io, "I")
    print(io, join(("$(LETTERS[code(p, i)+1])$i" for i in s), " "))
end

# σ_a σ_b = PHASE[a+1, b+1] σ_(a xor b in symplectic form)
const PHASE = ComplexF64[1 1 1 1
                         1 1 im -im
                         1 -im 1 im
                         1 im -im 1]

"""
    mul(p, q) -> (phase, r)

Product of Pauli strings, `p * q = phase * r` with `phase ∈ {±1, ±i}`.
"""
function mul(p::Pauli, q::Pauli)
    ph = ComplexF64(1)
    common = support_mask(p) & support_mask(q)
    while common != 0
        i = trailing_zeros(common) + 1
        ph *= PHASE[code(p, i)+1, code(q, i)+1]
        common &= common - 1
    end
    return ph, Pauli(p.x ⊻ q.x, p.z ⊻ q.z)
end

const SIGMA = (ComplexF64[1 0; 0 1], ComplexF64[0 1; 1 0],
               ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])

"""Dense matrix of `p` on `N` qubits, site 1 as the leftmost Kronecker factor (tests only)."""
function dense(p::Pauli, N::Int)
    return foldl(kron, (SIGMA[code(p, i)+1] for i in 1:N))
end

# ---------------------------------------------------------------------------
# Observables: real linear combinations of Pauli strings.

const Observable = Vector{Tuple{Float64,Pauli}}

observable(p::Pauli) = Observable([(1.0, p)])
observable(terms::Tuple{<:Real,Pauli}...) = Observable([(Float64(c), p) for (c, p) in terms])

# ---------------------------------------------------------------------------
# Generating sets for the NPA hierarchy.

# all increasing site tuples of length w inside `window` with last - first ≤ range
function _site_subsets(window::AbstractVector{Int}, w::Int, range::Int)
    out = Vector{Vector{Int}}()
    function rec(cur, start)
        if length(cur) == w
            push!(out, copy(cur))
            return
        end
        for k in start:length(window)
            s = window[k]
            !isempty(cur) && s - cur[1] > range && break
            push!(cur, s)
            rec(cur, k + 1)
            pop!(cur)
        end
    end
    rec(Int[], 1)
    return out
end

"""
    monomials(N, level; range = N - 1, window = 1:N)

Generators of the level-`level` NPA moment matrix: the identity and every Pauli
string of weight ≤ `level` whose support lies in `window` and spans at most
`range` (distance between first and last site). Products of Paulis on the same
site reduce to a single Pauli, so these are all distinct monomials of degree
≤ `level` up to phases.
"""
function monomials(N::Int, level::Int; range::Int = N - 1, window = 1:N)
    @assert N ≤ 64
    win = collect(window)
    out = Pauli[IDENTITY]
    for w in 1:level
        for subset in _site_subsets(win, w, range)
            for letters in Iterators.product(ntuple(_ -> 1:3, w)...)
                p = IDENTITY
                for (s, c) in zip(subset, letters)
                    p = setcode(p, s, c)
                end
                push!(out, p)
            end
        end
    end
    return out
end
