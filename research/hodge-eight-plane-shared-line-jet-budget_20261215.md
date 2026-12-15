# Shared lines sharpen the eight-plane normal-jet budget

For the [eight-plane arrangement](https://github.com/hodge-computer/sextics/blob/main/data/eight-plane-configuration/why.md), consider a degree-seven section containing **all eight planes**, with isolated singularities on their union, all of them ordinary double, triple, or quartic points. The [single-plane calculation](https://github.com/eliottcassidy2000/math/blob/1744892617c8c1aa98d1aa0bb604a3d59c93bf42/research/heraclitus_hodge_contained_plane_ordinary_point_normal_jet_budget_20261215.md) gives length 91 on each plane. The shared lines carry a second, independent budget: each has **total multiplicity charge 11**, with an ordinary r-fold point spending r−1. Combining the budgets bounds the number of distinct ordinary quartic points on the entire union by **52**, rather than summing eight per-plane caps to get 80. This uses the prescribed contacts, as in the [marked-jet card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md), not just the number of components.

## The exact shared-line divisor

More generally, take two distinct planes P,P' on a smooth sextic fourfold X, meeting in a line L, and a degree-e section of X containing both planes. Along L the normal derivative of the section vanishes on the two disjoint normal directions N_(L/P) and N_(L/P'), both isomorphic to O_L(1). These embed as subbundles with independent fibers. Meanwhile the ambient normal sequence is
```
0 → N_(L/X) → O_L(1)^4 → O_L(6) → 0.
```
It gives degree −2 for N_(L/X). The quotient after removing the two plane directions is a line bundle of degree −4. Thus the remaining derivative is a section of O_L(e+4), whose zero support is exactly the section's singular points along L. It cannot be identically zero if those singularities are isolated.

At an ordinary r-fold point, let v be a nonzero tangent along L, and f_r the first homogeneous term of the local equation of the section on X. The leading coefficient of this restricted normal derivative is d f_r(v). It is nonzero by smoothness of the projective tangent cone; it annihilates the two plane tangent spaces because f_r vanishes identically on each. It therefore evaluates nontrivially on the remaining normal quotient. In a local parameter on L this gives vanishing order exactly r−1. Summing the orders gives e+4=11 for degree seven. No transversality of a generic plane curve is needed.

## A joint count rather than eight separate counts

The sign-cube planes have 12 shared lines at Hamming distance one and six coordinate-axis points. Each plane contains three shared lines and three axis points; each of its axis points lies on two of its shared lines. A non-axis shared-line point lies on two planes, and an axis point is on four planes. Every axis point is singular on the section: the four local plane tangent spaces span the four-dimensional tangent space of X, so the derivative of any section containing them is zero there.

In one plane let a_j be the three axis charges (r−1 in {1,2,3}), let k count its axis quartics, and let t count its quartics on shared lines away from axes. The total charge of non-axis points on its three lines is 33−2Σa_j. Their contribution to the **plane** length is at least that charge plus 6t, because a quartic spends 9 rather than 3; doubles are exact and triples spend more. Axis points spend Σa_j² from the plane length. Consequently the number of quartics interior to this plane is at most
```
floor((58 + Σ(2a_j−a_j²) − 6t)/9) ≤ floor((61−4k−6t)/9).
```

Charge the interior quartics wholly to the plane, shared-line quartics one half each, and axis quartics one quarter each. The resulting per-plane upper bound is floor((61−4k−6t)/9)+t/2+k/4. Increasing t by two cannot increase it, so t=0 and t=1 suffice. For k=0,1,2,3 the maxima are 26/4,25/4,24/4,23/4, respectively. Summing over eight planes gives 52. In fact if K of the six axis points are quartics, the same calculation gives the upper bound 52−K, since each such point counts toward k in four planes.

The number 52 is sharp **for these numerical budgets**, not an assertion of geometric existence. Make all six axes double, take one non-axis quartic on each of four parallel shared lines (one cube perfect matching), and none on the other eight lines. Fill the line charges with six or nine non-axis doubles, respectively. Each plane then has length 55 still available and can put six quartics plus one double in its interior. This gives 52 distinct quartics and respects the involution at the level of the mark counts. The actual section realizing these local patterns, a support correspondence, and the Hodge certificate are not supplied.
