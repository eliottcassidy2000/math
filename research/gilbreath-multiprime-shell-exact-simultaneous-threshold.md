# The multiprime shell threshold is a simultaneous approximation condition

This extends the [two-prime continued-fraction threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2bb4dd762363360887981d4/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) without slicing off a pair of prime weights. Fix d+1 positive weights a_1,…,a_d,b and write α=(a_1/b,…,a_d/b). The phase shell consists of positive integer vectors (n_1,…,n_d,m) with T−ℓ < a·n+bm ≤ T. This is the fixed-support model when the weights are prime logarithms and T absorbs the constant signed drift shift. Write h=ℓ/b, 0<h≤1.

**Exact criterion.** For any τ>0, the uniform relative shell-count law in every sequence h T^(1/τ)→∞ is equivalent to
```
inf_{q≥1} q^τ max_i ||q α_i|| > 0.
```
If the criterion holds, the marked simplex shares and scaled depth also converge jointly to independent uniform laws (uniform simplex law for the shares). One can simultaneously retain the whole exponent register modulo any M with M=o((T h^τ)^(1/(τ+1))); the residue classes then have uniform relative asymptotics, independently of the continuous marks. If the criterion fails, there are empty shells in that width regime. In particular, at the density scale ℓT^d→∞, the exact condition is simultaneous bad approximability at exponent 1/d. No claim is made that a given tuple of prime logarithms satisfies this condition.

## Sufficient condition: a short dual vector is the only obstruction

Use the lattice Λ={(n/T,(α·n+m)/h): n∈Z^d,m∈Z}. Its covolume is 1/(T^d h); its dual consists of (T(v−qα),hq) for integers v,q. The dual vectors with q=0 have length at least T unless zero. With q≠0 the infinity norm is at least
```
max(cT|q|^(−τ), h|q|) ≥ (c T h^τ)^(1/(τ+1)).
```
Hence by [Banaszczyk's Euclidean lattice transference bound](https://paperzz.com/doc/7332762/new-bounds-in-some-transference-theorems-in-the-geometry-of), the covering radius of Λ is O((T h^τ)^(−1/(τ+1))). This uses only fixed dimension and the stated Diophantine constant. The covering radius of each residue coset of MΛ, considered as a translated lattice, is M times as large.

Translate the last coordinate by −T/(b h). In the new coordinates (x,y), the window is −1<y≤0, x_i≥1/T, and
```
a·x ≤ 1−b/T + (bh/T)y.
```
The region stays in a fixed bounded box, with a bounded number of planar facets. At covering radius ρ≤1, the fundamental Voronoi cells centered inside the region differ from the region only in a ρ-neighborhood of its boundary, of volume O(ρ). Therefore the absolute error in count, divided by point density, is O(ρ). The volume itself equals 1/(d!∏ a_i)+O(1/T), giving leading count ℓT^d/(d! b∏ a_i). The same argument applies to any fixed box in the first d named shares a_i x_i and scaled depth −y, with a constant independent of the shell placement or the exponent residue. The last share differs from 1−a·x by at most ℓ/T. Each residue class has density T^d h/M^(d+1); the relative error against the full-volume normalization of that class is O(T^(−1)+M (T h^τ)^(−1/(τ+1))). This proves the claimed limits and, for fixed marks, gives vanishing total variation of the discrete marginal even when M grows at the stated rate.

## Necessary condition: a simultaneous approximation puts every candidate on a coarse grid

If there is no exact common denominator and the infimum is zero, choose q→∞ with δ=max_i||qα_i|| and δ q^τ→0. Choose T comparable to q^τ/√(δ q^τ), varying it by at most b/q to place T/b modulo 1/q halfway between grid points. All candidates with positive exponents and height at most T have n_i=O(T). Every α·n mod 1 is within O(Tδ/q)=o(1/q) of the grid (1/q)Z modulo 1, since the simultaneous numerator vector consists of integers. Set h=1/(10q); the arc (T/b−h,T/b] misses the grid and its small neighborhoods. Thus the shell is empty while hT^(1/τ)→∞. If there is an exact common denominator, take its multiples as q and choose any T of faster growth than q^τ, with the same endpoint placement; the discrepancy to the grid is then zero. This proves the converse already for the unmarked count.

The geometrical distinction is between a bounded-scale covering cell, which gives a uniform marked statistic, and a short dual vector, which stacks all allowable phases on separated shelves. The result concerns wheel phases rather than actual consecutive primes or the Gilbreath leading column.
