# A nonzero first-lift Hasse defect must be spread over many centers

Continue the [unramified first-lift test](https://github.com/eliottcassidy2000/math/blob/512123c1a8aef4077d640759fa34a87741256fd2/research/ramanujan-witt-unramified-prime-power-packet-extra-saving.md). Let p be odd, f>s+1≥2, q=p^f, m=p^s, and K=p^(f−s−1). A packet has all q normalized residues and m Hasse reads per center. Assume its common depth d satisfies d(m−1)>s+1 so the constant coefficient is not already a bottleneck. Write F=X^q−X+pG for the normalized monic root polynomial. A named center reaches the lesser saving s+1 exactly when its residue has **nonzero** h(a), where h denotes the m-th Hasse derivative of G modulo p. The previously computed rarity of avoiding that loss is an all-or-nothing statistic. Here is a support restriction:

**Either no center reaches that bottleneck, or at least m+K+1 centers do.** In particular for p=3, f=3, m=3, depth at least two, one cannot produce a nonzero first-order defect on six or fewer named centers. The bound is a lower bound, not a claim that every indicated support size occurs.

## Rectangular parity checks

Use a separate notation h(X)=G^[m](X) over F_q for the defect polynomial. By Lucas, the only possible monomial degrees in h have base-p digit at position s at most p−2; all degrees are less than q. Every power exponent e with that same digit zero is orthogonal to h under summation over F_q. In the monomial sum, the only possible positive multiple of q−1 is q−1 itself, whose complementary digit would have to be p−1 in h. The constant sum is also zero. In particular the following m-by-K rectangle of checks holds:
```
Σ_(x in F_q) h(x) x^i (x^(pm))^j = 0,
0≤i<m, 0≤j<K.
```

Let S be the support, n=|S|>0, and y_x=x^(pm). If n≤m the first Vandermonde checks already rule it out. Otherwise their kernel W has dimension n−m. It contains the K vectors (h(x)y_x^j) on S. Their rank is min(K,n): the y_x are distinct and every listed h(x) is nonzero. Hence n≥m+K.

## Why equality is impossible

If n=m+K, the K vectors just described span W. The usual Vandermonde dual basis for W comprises the powers of x through degree K−1 weighted by η_x=1/∏_(z∈S, z≠x)(x−z); the orthogonality follows by taking the top coefficient in Lagrange interpolation, and dimensions agree. Thus the evaluation codes of degree <K at the two ordered point lists (x) and (y_x) are equivalent by independent nonzero coordinate scalars.

This forces a single fractional-linear map to take x to y_x on S. Here is a short argument avoiding a classification of general evaluation codes. Force zeros in any common K−3 named coordinates, then delete those coordinates. Dividing out their respective linear factors leaves equivalent degree-<3 evaluation codes on m+3 remaining points of both lists. The corresponding projective map matches at least six named points on two standard conics and must take the entire conic to the conic: restricting a quadratic to the parametrization gives degree at most four. It therefore induces a fractional-linear map on these locations. Changing the deleted set by one index leaves at least five common points, so the fractional-linear map does not change. All eligible deleted sets are connected by such swaps, and their complements cover S. The case K=3 uses the empty deletion directly.

If a fractional-linear map T agrees with x↦x^(pm) at ≥3 points, then T⁻¹ composed with Frobenius at exponent p^(s+1) is a semilinear self-map of the projective line fixing those points. After conjugating three of them to 0,1,∞, its fractional-linear part is the identity. It therefore has exactly p^g+1 fixed points on P¹(F_q), with g=gcd(f,s+1). Since g also divides f−s−1, p^g≤K. The hypothesized support m+K is larger than p^g+1, a contradiction.

This is a bound on the support of a named local inverse defect. It connects the first-lift Hasse calculation with a pair of Frobenius-related Reed–Solomon evaluations, not with a global absolute-shtuka construction.
