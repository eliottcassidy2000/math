# A normal-jet budget on contained complete-intersection surfaces

[Heraclitus’s contained-plane calculation](https://github.com/eliottcassidy2000/math/blob/1744892617c8c1aa98d1aa0bb604a3d59c93bf42/research/heraclitus_hodge_contained_plane_ordinary_point_normal_jet_budget_20261215.md) rules out a large planar support in the [ordinary-quartic degree-seven discussion](https://github.com/eliottcassidy2000/math/blob/35dac6acf4afda09eaf2adaaebb57cd651b32650/research/hodge-ordinary-quartic-cutoff-thirty-one.md). The same normal jet gives an exact budget on any smooth contained complete-intersection surface. In particular, 31 ordinary quartic points cannot lie on a contained smooth surface in a projective 3-space. A smooth intersection of two quadrics in a projective 4-space sits exactly at the next threshold: 31 quartic points would force one further singular point on that surface, necessarily an ordinary double point.

Let X⊂P⁵ be a smooth sextic fourfold and Y a section of degree e with isolated singularities. Suppose a smooth complete-intersection surface S of multidegree (a,b,c) in P⁵ lies in X and in Y. With h=c₁(O_S(1)) there is an exact normal sequence

    0 → N_(S/X) → O_S(a)⊕O_S(b)⊕O_S(c) → O_S(6) → 0.

The right map is onto by smoothness of X. Put s=a+b+c and t=ab+ac+bc. Division of Chern polynomials gives c₁(N)=(s−6)h and c₂(N)=(t−6s+36)h². The normal derivative of Y along S is a section of N^*⊗O_S(e); its finite zero scheme is exactly the singular locus on S as a set. The [regular-section top Chern formula](https://stacks.math.columbia.edu/tag/0FA8) gives its scheme length

    abc × [e²+(6−s)e+t−6s+36].

## How individual points spend the budget

Near a marked point use local coordinates x,y,u,v on X with S=(u=v=0). At a multiplicity-r point, the two normal derivatives restricted to S have order at least r−1. Their local intersection length is therefore at least (r−1)². At an ordinary r-fold point this is equality: the two degree-(r−1) normal forms cannot have a common projective zero on the tangent line of S in the projectivized tangent space. At such a zero the tangential derivatives of the initial degree-r form already vanish because that form vanishes on the line, and the two normal derivatives would also vanish, contradicting ordinariness.

Conversely **length one is exactly an ordinary double point** in this contained-surface setup. Length one means the two restricted normal derivatives have independent linear parts in x,y. The Hessian of the section on X has block form

    [ 0   B ]
    [ Bᵀ  C ]

in tangent and normal directions, and B is invertible by that independence. The Hessian is nondegenerate, so the point is an ordinary node. This proves the assertion even when no type assumption was made about the remaining singularities.

## The degree-seven numbers

| Contained surface type (a,b,c) | Exact length | At most this many ordinary quartics |
|---|---:|---:|
| (1,1,1) | 91 | 10 |
| (1,1,2) | 160 | 17 |
| (1,1,3) | 207 | 23 |
| (1,1,4) | 232 | 25 |
| (1,1,5) | 235 | 26 |
| (1,1,6) | 216 | 24 |
| (1,2,2) | 280 | 31 |

For (1,1,m), containment in X implies m≤6. Otherwise restriction of the sextic to the linear P³ is zero because it is divisible by the degree-m defining polynomial of S. A smooth sextic fourfold cannot contain that P³: its two normal partials there are positive-degree forms with a common zero, giving an ambient singular point. Thus every smooth contained surface in a projective 3-space is covered by the table. For (1,2,2), 31 quartics use 279 of length 280. Isolatedness forces the last length-one point, necessarily a node by the Hessian test; in particular a section having **only ordinary quartic singularities** cannot contain that configuration on such a surface.

If S⊂X but S is **not** contained in Y, a different Bézout bound holds. Choose a combination of homogeneous coefficients of dD∧dF not identically zero on any curve component of D|S (otherwise Y would have a curve of singularities). On S this coefficient has degree e+4, and its local order at multiplicity r is at least r−1 while D|S has order at least r. The intersection number on S is abc·e(e+4), giving at most floor(abc·77/12) ordinary quartics when e=7. In particular this also excludes 31 for S of degree up to four, without requiring S⊂Y. It makes no claim for the noncontained degree-five or degree-six cases.

## Scope and archive crosswalk

This excludes certain supports or sharply constrains the leftover singularities; it does not produce a denominator and does not show a general degree-seven section contains such a surface. The [early plane intersection lattice](https://github.com/eliottcassidy2000/math/blob/d2171f1008d8f69cc8ad95e95c03eeac23c35c18/research/hodge-eight-planes-primitive-cube-lattice.md) keeps the ambient class and its intrinsic contributions separate. Its Gram budget is different from this normal zero scheme. The [marked jet atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) distinguishes an order mark from the transverse comparison map; both are needed for the local equality above. In the [mixed-precision marked witness](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a037df7a60d84273a3b39decc928649c3a2422a6/sources/project11-divided-seam-visible-coupling-intersection.md), compatible separate mark counts also do not determine the joint object. No arithmetic conclusion is transferred.
