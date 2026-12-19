# The Pell common clock has one sign bit per connected component

Use the [marked Pell residue criterion](https://github.com/eliottcassidy2000/math/blob/20a3dba7d4c884edbde2954b7d04b7c4bea24292/research/gauss-erdos-367-935-sharp-transfer-and-marked-pell.md) in the lower-bound construction for Erdős #367 and #935. Prescribe any finite bank of different eligible odd primes with their required positive depths. Let d_i be the odd half-order of the Pell unit at the stated depth. Each requirement offers two signed classes, characterized by

    2t ≡ −1 or +1 mod d_i.

Here d_i>1: an order of two would give u≡−1 mod p, while the coefficient of √8 in u is a unit for odd p. The two root classes are thus distinct.

Make a graph on the marked prime powers, joining i to j iff gcd(d_i,d_j)>1. If this graph has c components and H=lcm_i d_i, then **exactly 2^c classes modulo H** realize the whole bank, of relative density 2^c/H. An explicit multilinear count of how many prime-power requirements use the plus factor is

    ∏_(components C) (1+z^|C|).

More generally replace z^|C| by a product of variables indexed by the primes in C; evaluate at positive weights if pricing marked factors instead of merely counting their numbers.

## Proof and compression

Since a common divisor of the d_i is odd, two opposite signs are incompatible exactly when their moduli have a nontrivial common divisor: it would have to divide 2. Thus each component chooses one sign, and these choices are sufficient by the generalized CRT (equal signs are always compatible). Component lcms are pairwise coprime. One can therefore compute the residue in two stages: combine all same-sign requirements to one signed congruence at the component lcm, then apply ordinary CRT across components. Distinct bit choices give distinct classes, because they differ on at least one modulus d_i>1. This also proves the polynomial.

There is no need to build the complete gcd graph to understand the topological rule: use a hyperedge for each prime factor of a clock modulus, putting all moduli sharing that factor in that hyperedge. Those hyperedges generate the same components. On **adding** depth or a new arithmetic constraint, any new overlap merges components and removes one free sign per merge; all eligible plus/minus choices inside a merged group collapse to a single bit. On **forgetting** some marks, an old solution family restricts to the new one exactly when the signs on surviving fragments of every old component still agree. In particular forgetting marks need not be surjective on orientation choices, even though every individual retained mark is still feasible alone.

For the [smooth Pell lower bound](https://github.com/eliottcassidy2000/math/blob/77ef7b5ce5f1598c69f7bdcbb9af708650bfbec3/research/erdos367-935-square-root-log-loss-pell-lower-bound.md), this makes explicit what the single common-sign choice forgets. It changes the multiplicity of admissible phase classes but does not itself lower the lcm overhead or improve the unconditional height bound. It is a support-and-gluing theorem for the Pell construction, not a pointwise upper bound on arbitrary triples.