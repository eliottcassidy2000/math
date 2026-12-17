# Exact onset of proper-power Chebotarev loss in symmetric and alternating groups

**PROVED group-theoretic refinement of the rational-base transfer.** The [marked proper-power surcharge](https://github.com/eliottcassidy2000/math/blob/67a97fa7259c8134e8b1cb627fb517a264176f46/research/chebotarev-rational-base-proper-power-surcharge.md) starts at the least f≥2 for which a target σ of order n has a power root g with g^f=σ and ord(g)=nf. A conjugacy condition is equivalent for existence, by conjugating g. Here the onset is read exactly from the cycle partition in S_d and A_d. This is the permutation counterpart of keeping the marked powering orbit in the [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not an estimate for distribution in any class.

## Only primes can be first

If such a g exists at f and ℓ is any prime dividing f, then h=g^(f/ℓ) has order nℓ and h^ℓ=σ. Thus the least f is a prime, or it does not exist. In fact every prime divisor of a contributing f must pass the following tests.

Write m_j for the multiplicity of length j in σ, including fixed points. In S_d a prime ℓ is eligible precisely as follows:

- If ℓ divides n, every m_j for ℓ|j must be divisible by ℓ.
- If ℓ does not divide n, some m_j must be at least ℓ.

Indeed an ℓ-th power of a cycle either leaves one cycle of its original length (if coprime to ℓ), or splits a cycle of length ℓj into ℓ cycles of length j. Thus all σ-cycles of lengths divisible by ℓ must be bundled in groups of ℓ, and bundles of ℓ at other lengths are optional. A specified bundle has an actual root obtained by interleaving the ℓ cycles; at an unbundled length one takes the appropriate inverse exponent modulo that length. When ℓ|n the maximal ℓ-adic order in σ necessarily acquires one extra ℓ-power in the root. When ℓ∤n this happens exactly when a bundle is used. For other prime factors the cycle orders are unchanged.

## The additional alternating-group test

For odd ℓ the answer is unchanged for an even σ, since raising to an odd power preserves permutation sign. For ℓ=2:

- If n is even, first require all m_j for even j to be even. Put B=Σ_(even j)m_j/2. A root in A_d exists iff B is even **or** some odd j has m_j≥2.
- If n is odd, a root in A_d exists iff Σ_j floor(m_j/2)≥2 (all occupied lengths are odd).

Every 2-bundle gives one even-length root cycle and hence a negative sign factor. All unbundled cycles are odd. In the first case, the forced B pairs supply the additional 2-order, and an optional odd-length pair can toggle the sign. In the second case an even positive number of pairs is needed, both to raise the order and to make the resulting permutation even. This criterion applies to each individual permutation, including in a split alternating conjugacy class: the interleaving constructs a root of the actual marked target, not only a cycle partition.

## Consequences for the rational-base surcharge

All distinct cycle lengths give f_*=∞ (in either group, when the target belongs to it). A transposition in S_d has f_*=3 starting at d=5; it has no proper-power contribution for d=2,3,4. A double transposition in S₄ has f_*=2, while in A₄ and A₅ it has no proper-power contribution. In A₆ it has f_*=2, witnessed by a 4-cycle times a disjoint transposition. For a single 3-cycle in A₆ there is no unramified residue-degree surcharge, while in A₇ there can be one starting at f=2, by bundling four fixed points into two transpositions. The ramification term remains separate.

The [transfer formula](https://github.com/eliottcassidy2000/math/blob/67a97fa7259c8134e8b1cb627fb517a264176f46/research/chebotarev-rational-base-proper-power-surcharge.md) now has a cycle-partition recipe for replacing the generic square-root term by a prime-dependent root scale, or deleting it; its abelian analytic input is unchanged. This is not a Lean replay, unconditional Chebotarev speedup independent of hypotheses, or a construction of an absolute shtuka.
