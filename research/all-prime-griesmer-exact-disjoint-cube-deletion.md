# Disjoint cube deletions: no separate odd-prime gap is needed

This removes the arithmetic-gap restriction from [Hadamard's large-margin Griesmer construction](https://github.com/eliottcassidy2000/abstract-structures/blob/01636553517aadb08ae72e66473a35bb9431edf7/abstract-concepts/robust-integral-lattice-all-rank-griesmer-via-simplex-gap.md). The **same** integer banks already have the full margin whenever the coordinate-subcube deletions pack. In rank six this settles the named margin 68 target at length 136, and all margins above 64. No enumeration or prime bound is needed.

## Per-copy inequality over any field

Let V={0,1}^d. Delete the nonzero vertices of coordinate subcubes S_1,…,S_j with pairwise disjoint coordinate supports and dimensions s_1,…,s_j. For every nonzero linear form ℓ over any field, the remaining cube has at least
```
2^(d−1) − Σ 2^(s_h−1)
```
vertices at which ℓ is nonzero. Counting the origin or not makes no difference. If ℓ vanishes on all deleted subcubes, none of its nonzeros is lost, and pairing along any active coordinate gives the full lower bound.

Otherwise choose an active coordinate i from one deleted subcube S, with coefficient λ≠0. Pair all cube vertices along i. Each pair has at least one nonzero; those with two nonzeros are the surplus above 2^(d−1).

* Inside S the complete pairs have side length two in direction i. Its surplus above half its size is **exactly** the number of pairs having two nonzeros in S.
* For a different deleted subcube T of dimension s, pair v in T to v+e_i. The number of such pairs with two nonzeros is
  `2^s − #{v: ℓ(v)=0} − #{v: ℓ(v)=−λ}`.
  If ℓ is nonzero on T, the last fiber has size ≤2^(s−1) (pair along an active coordinate of T), so this count pays at least T's nonzero surplus over half. If ℓ vanishes on T, T loses no nonzeros and need not charge any pairs.
* These charged pairs are disjoint. Their tails have i-coordinate zero, lie in their respective disjoint-support subcubes, and any possible shared tail is the origin, whose pair is not charged. Therefore each deletion's extra nonzeros above half can be charged without using any other deletion's surplus.

Subtracting the nonzeros lost in the deletions proves the bound. Nothing in the argument distinguishes odd characteristic from characteristic two. It matters that the supports are disjoint **within each copy**, and that the subcubes share the origin, not arbitrary translates.

## Griesmer construction

Write margin m=LM−u with M=2^(d−1), L=ceil(m/M), 0≤u<M; write w for the binary weight of u. For each nonzero bit 2^j of u, delete a coordinate subcube of dimension j+1 from one of L labeled copies, with disjoint supports within each copy. This can be done exactly when those selected dimensions pack into L boxes of size d (for this coordinate realization). Add the per-copy bounds: the surviving nonzero count of any form is at least LM−u=m, over every field. The column count is
```
L(2^d−1) − 2u + w = Σ_(j=0)^(d−1) ceil(m/2^j),
```
the binary Griesmer minimum as in the source note. Pair the dimensions 1 and d−1, 2 and d−2, and so on, with a possible half-size singleton. Every bit subset thus fits in ceil((d−1)/2) boxes. Consequently simultaneous Griesmer optimality holds in rank d≥3 at every
```
m > (ceil((d−1)/2)−1) 2^(d−1),
```
as well as every exact multiple of M and any smaller margin whose dimensions happen to pack. For rank six margin 68, remove dimensions 5,4,3 from the three copies; the count is 189−(31+15+7)=136. The more general effective [resultant-pencil lifting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2de2b05fd9c883c424f2e4394e867413a0cccdb2/sources/robust-integral-lattice-banks-effective-local-global-resultant-pencil.md) allows large arbitrary integer entries; this construction retains the *same binary columns* and needs no CRT perturbation. These are local comparison banks, not an absolute-shtuka construction or a bound on the height of an arithmetic section.
