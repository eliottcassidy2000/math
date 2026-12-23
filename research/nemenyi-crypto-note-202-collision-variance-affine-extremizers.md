# Exact direction-collision variance and affine extremizers

2026-12-23. Circular pass 21/223. [Note 202](https://github.com/anthropics/crypto-notes/tree/main/notes/000202-random-codes-optimal-list-decoding), README's mathematical coincidence/affine-splitting picture. This is a standalone finite geometric probability law, not a new list-decoding theorem or algorithm.

Let A be any L-point subset of F_q^n. Draw a uniform linear functional ℓ on the ambient space and count unordered pairs of points having equal labels:
C=|{{x,y}⊂A:ℓ(x)=ℓ(y)}|.
For each projective direction D (one-dimensional linear space), let m_D be the number of unordered pairs in A with difference in D. Then
E C=binom(L,2)/q, Var(C)=(q-1)/q² sum_D m_D².
Proof: the indicator for any pair in direction D is exactly 1[ℓ(D)=0]. Distinct projective directions are linearly independent and their indicators are pairwise independent, while every pair on one direction contributes the same indicator. This identity distinguishes actual parallel pair clusters from the aggregate number of pairs. In particular variance is controlled by direction concentration, not by affine dimension alone.

## Complete binary equality cases
For q=2 and L>=2, every m_d<=floor(L/2) because the pairs of fixed nonzero difference d are disjoint. Therefore
binom(L,2)/4 <= Var(C) <= floor(L/2) binom(L,2)/4.
The lower bound holds with equality exactly when no difference is repeated (a binary Sidon set); a set of L independent basis vectors in dimension at least L realizes this. The upper bound holds with equality precisely as follows:
- even L: A is one affine flat (necessarily L a power of two);
- odd L>=3: A is one affine flat with exactly one point removed (necessarily L+1 a power of two).

Proof: equality holds iff every nonzero occurring difference has exactly floor(L/2) pairs. If L even this says A+d=A for every d∈A+A; translate so that 0∈A and deduce A closed under addition. Conversely a flat has L/2 pairs for each nonzero difference in its direction space.

If L odd, write D=A+A, including 0. Counting all unordered pairs yields |D|-1=L, since each positive direction count equals (L−1)/2. For d=x+y∈D nonzero, A+x and A+y both lie inside D; translating the latter by d gives the former, so |D∩(D+d)|>=L. The intersection is invariant under adding d, and hence has even cardinality. Its size is consequently at least L+1=|D|, proving D+d=D for every d∈D. Thus D is a linear space. A translated copy A+x is contained in D and misses exactly one point. Conversely a flat with one point removed loses one of the original (L+1)/2 pairs for every nonzero direction, so the upper bound is attained.

The upper bound is therefore strictly unattainable at all other cardinalities, even if the ambient dimension is arbitrarily large. In sizes L=7 and 8 the exact upper variances are 63/4 and 28. At L=15 and 16 they are 735/4 and 240. These are sharp direction-cluster transitions, not proof that arbitrary lists meet a decoding bound.

## Distribution at the upper extremizers
For a d-flat, restriction of ℓ to its direction space is either zero (probability q^-d for any field) or nonzero. Over F2, if zero then C=binom(2^d,2); otherwise equal shores yield C=2 binom(2^(d-1),2). For a punctured d-flat the zero-restriction value is binom(2^d−1,2), and every nonzero restriction gives binom(2^(d-1),2)+binom(2^(d-1)−1,2). Hence at equality the entire collision distribution is two-point, not just its variance. Both flat and punctured-flat law follows from a single named direction observation.

## Archive joins
- [October complement-line shattering](https://github.com/eliottcassidy2000/math/commit/993de01394dea261c50d4bd9c992f8bfd1325ecc): actual direction orbit labels govern whether two contacts can merge.
- [June overlap factorial moments](https://github.com/eliottcassidy2000/math/commit/ce07a961b0f200fca93b37e5d76eeb101fe137df): the second moment charges pairs of contacts that share a hidden direction.
- [March Vandermonde tournament co-occurrence](https://github.com/eliottcassidy2000/math/commit/fcfe141f76226fd11f774a3b4a24a98ace0f0b97): the exact moment depends on the named carrier rather than only on its cardinality.
This gives a separate finite geometric extremizer in the spirit of the active-tree/affine flag work; it does not refine the source's probabilistic coding guarantee.
