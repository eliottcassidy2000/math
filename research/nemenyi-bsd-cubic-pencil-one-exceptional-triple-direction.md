# A Weierstrass conjugate packet has at most one triple pencil direction

The [weighted pencil rationality bound](https://github.com/eliottcassidy2000/math/blob/dd3da1deab14522d3ab9cbf25fb340deecb5cda6/research/nemenyi-bsd-weighted-multipencil-rationality-and-cubic-bound.md) uses that every line meets a nonsingular Weierstrass cubic in at most three points. There is a stronger restriction on a *fixed* algebraic point P=(x,y) on y²=x³+Ax+B: among all rational projective directions, **at most one pencil has relative field degree three**. At most as many have relative degree two as there are involutions in Aut(Q(x,y)/Q).

Here “pencil” means the linear form x or y−mx with m rational, not the full arbitrary degree-three map of the elliptic curve. The field stays fixed as the pencil changes. This is an elementary geometric refinement of the final rationality test, not a proof of the sector inequalities.

## Triple pencils: Vieta gives a harmonic two-shore network

Write D=[Q(x,y):Q] and let S be the D conjugates of P. Vertical lines have at most two affine points, so a relative degree-three pencil has a finite slope m. The fibers of y−mx on S are triples, and these triples exhaust the intersections with their affine lines. On a line y=mx+b, the x-coordinates solve
`X³−m²X²+(A−2mb)X+(B−b²)=0`.
Each triple has x-sum m². Consequently
`m² = 3 Tr_F/Q(x)/D`.
If there are two slopes, they must be m and −m with m≠0.

Put u=y−mx, v=y+mx. For each u value, the mean x over its three conjugate neighbors is m²/3; since v=u+2mx, the mean v is u+2m³/3. Conversely for each v, the mean u is v−2m³/3. Form the bipartite graph of u-values and v-values, with one edge per conjugate point. Each vertex has three neighbors, and there are no parallel edges: the two forms recover x and y together. After replacing the v-label by v−2m³/3, every label is the average of its three neighbors. A harmonic labeling of a finite graph is constant on each connected component (apply the maximum principle to real and imaginary parts). But a u vertex has three distinct v-labels. Contradiction.

The exceptional direction can occur: on y²=x³+x²−2, the point (a,a), a³=2, has the rational diagonal pencil y−x. Passing to short Weierstrass coordinates x'=x+1/3 preserves its relative degree and the exceptional slope m=1.

## Double pencils and a sharper pooled estimate

For relative degree two, F=Q(x,y) is a quadratic extension of the pencil field and has a unique nontrivial involution over it. The involution determines the pencil direction, because its nonzero displacement on (x,y) can be annihilated by at most one rational projective form. Hence the number of double directions is bounded by the number of involutions of Aut(F/Q), and is zero if F has no such involution. The vertical pencil, when double, uses elliptic negation (x,y)→(x,−y).

With K equally weighted distinct pencils and marked sector inequalities on the same fixed point, let I be that involution count and let t=1 if a triple pencil is possible (in particular 3 must divide D), zero otherwise. The average harmonic prime-field mass is bounded by
```
  [1 + (2t + min(I,K−t))/K] / D
```
when t≤K; the earlier pair-incidence bound also remains available and one can take the smaller. More precisely the contribution above 1/D is exactly one extra weight for each double direction and two for the sole triple direction, divided by D, when all reported sector masses equal their genuine harmonic limits. A finite generic bank of I+2 directions is guaranteed to contain a primitive pencil. If D is odd, I=0, so any two distinct pencils include a primitive one, even when D is composite.

This is a direct use of both pencil labels, in contrast with [pooling their marginal Frobenius tapes](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md). The two-shore graph resembles a marked tournament comparison network, but Vieta supplies actual harmonic equations here, not just an analogy between local readouts. The missing Chapter 15 transfer still has to furnish the sector inequalities for the same point.
