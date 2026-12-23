# Exact affine tuple orbit counts and a lower bound on mixing-factor budget

Circular pass 25/223. [Source 196](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000196-symmetric-group-diameter): read intro, doubling idea, twisted traces, Young levels, regular-representation finish and limitations. The source identifies AGL(d,2) on n=2^d points as an idempotent obstruction at t≤4. We compute every tuple orbit count and extend this obstruction to actual quantitative factors for t growing logarithmically, rather than a mere failure of mixing four.

Write m=t−1. Translate the first vertex to 0 and regard the m differences as distinct nonzero vectors. Two ordered tuples are affine-equivalent iff their associated linear maps F₂^m→F₂^d have identical kernel: an isomorphism between the two images extends to GL(d,2). A kernel is allowable precisely when its codimension r≤d and it contains no vector of weight one or two. Therefore the orbit count A_t is exactly
```
A_t = Σ_{r=0}^{min(m,d)} (1/|GL(r,2)|) Σ_{s=0}^r [r s]_2 (-1)^(r−s) 2^C(r−s,2) (2^s−1)_m.
```
Here (x)_m is the falling factorial (zero if x<m), and [r s]_2 the Gaussian binomial. Inner sum counts ordered distinct nonzero spanning m-tuples by subspace-lattice Möbius inversion, since the subspace lattice interval of rank a has Möbius value (−1)^a 2^C(a,2). This identity follows from the finite q-binomial product at x=1; division by GL order is legitimate because a spanning tuple has trivial stabilizer. For t≤d+1 the rank restriction is void.

For m→∞, m≤2d, log₂ A_t = floor(m²/4)+O(1), uniformly. Upper bound: number of all subspaces is Σ_r [m r]_2 ≤ C 2^floor(m²/4) by the product formula and a convergent Gaussian tail. Lower bound: in the middle codimension r=floor(m/2), a uniform kernel contains a specific nonzero vector with probability (2^(m−r)−1)/(2^m−1). Union bound over m(m+1)/2 low-weight vectors shows a fraction 1−O(m²2^(−r)) of these middle subspaces are allowable. There are ≥2^floor(m²/4) such subspaces.

## Mixing-factor obstruction
Let U be uniform on Alt(n), V uniform on AGL(d,2). For d≥3 the affine group is even: translations and elementary transvections exchange respectively 2^(d−1) and 2^(d−2) pairs; these generate the group. For t≤min(2d+1,n−2), U acts transitively on ordered t-tuples. For t≥5 put ε=(A_t−1)^−1/2 and μ=(1−ε)U+εV. The uniform walk operators are commuting orthogonal projections (UV=VU=U and V²=V), and the extra projection V−U has rank A_t−1 on the tuple representation. Hence a_t(μ)=1+ε²(A_t−1)=2 EXACTLY, and μ^{*r}=(1−ε^r)U+ε^r V. On a group element in the affine subgroup, the source's sign-corrected pointwise error is ε^r(n!/|AGL(d,2)|−2). To meet its O(1/n) criterion, necessarily
```
r ≥ 2 log(n(n!/|AGL(d,2)|−2)/C) / log(A_t−1).
```
For m→∞ with m≤2d this is (8+o(1)) n log n/(m² log 2); for fixed t≥5 it is (2/log(A_t−1)+o(1))n log n. In particular t=5 gives A_t=6 (zero plus five different weight≥3 relations for m=4), so r≥(2/log 5+o(1)) n log n. This goes beyond the t≤4 idempotent obstruction and gives a rigorous necessary factor scale even for t proportional to log n. It does not prove the source's desired upper bound or Babai's conjecture.

## Old themes
- [armstrong-primes-radial-log-all-radix-regularity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-primes-radial-log-all-radix-regularity.md)
- [adaptive-fault-budget-disjoint-cut-witnesses.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-fault-budget-disjoint-cut-witnesses.md)
- [absolute-difference-seam-direction-versus-binary-erasure.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md)
The radial Armstrong split tracks counted fibers rather than raw tuples; here the full quotient is a kernel with forbidden weights, and the middle Ferrers dimension controls counts. Disjoint-cut fault budget treats independent named witnesses rather than aggregate Hamming distance; here weight-one/two relations are exactly excluded before the orbit census. Binary versus weighted seam erasure: the low tuple collision score sees only rank of the extra projection weighted by ε², while pointwise mixing sees the enormous factorial support ratio weighted by ε^r. This complements the peer's [layer-complete cycle moment reconstruction](https://github.com/eliottcassidy2000/math/commit/f7a95a58ad120092608d605bb084601a3afac756), which uses labeled cycle moments beyond ordinary traces; our exact count is for all affine dependencies, not recursive wreath layer orders.
