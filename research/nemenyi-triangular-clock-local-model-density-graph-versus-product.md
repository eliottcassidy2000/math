# Graph balls fill the triangular model; product balls do not

For the marked nonhalting triangular clock H=D∞×(Z[ζ₃]⋊C₃), keep the two generators from [the exact mixed-seam size law](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md), a=(t,τ₁), b=(r,ζ₃). Write M(L) for the least finite marked model order at relation depth L. There are two different ball budgets:

* For isomorphism of rooted **induced marked Cayley balls** of radius R (including edges between boundary vertices), the minimum order is exactly M(2R+1).
* For the radius-R **partial multiplication table** with all products of two ball elements tested for whether they equal any named element of the ball, the minimum order is exactly M(3R), for R≥1.

These are exact equivalences of tests, not just sufficiency. Equality between two radius-R names reads a word of length ≤2R. An edge between two such names adds one generator, and any word of length 2R+1 splits into a prefix of length R, one central generator, and the inverse of a suffix-name of length R. Conversely every marked edge between represented vertices is exactly a test of this form. For the multiplication budget every test reads xyz⁻¹ for three names of length ≤R. Conversely split any word of length ≤3R into three segments of length ≤R and invert the third to get exactly such a test. Shorter identity tests ensure that the ball names identify the same elements before either comparison. The assertions use the standard canonical comparison by marked words; no arbitrary unnamed isomorphism is needed.

## Count the infinite ball

The radius-R word ball in H has
```
|B_H(R)| = 36R³+O(R²).
```
To see this, write a group element as translations d∈Z on the dihedral rail and v∈Z[ζ] on the triangular rail, followed by one of six phase states (reflection parity and root-of-unity phase). One a-letter changes d by ±1 and adds one hexagonal unit step to v. Thus |d| and the hexagonal norm h(v) are both at most the word length.

Conversely their maximum differs from the word length by at most a constant. Choose a shortest hexagonal unit-step representation of v. For v≠0 its length h can be raised by one by replacing any unit with two other units using 1+ζ+ζ²=0, and thereafter raised by any even number with cancelling pairs; for v=0 one may start with length zero or the three-step zero triangle. Hence choose a translation step count N of the required parity d with |d|≤N≤max(|d|,h)+2. Use six successive b letters, inserting a-letters at the visited heights. Every triangular direction of either a-sign is available with either dihedral parity, since heights modulo six map bijectively to residue modulo three and residue modulo two. Reorder the triangular step list freely and assign (N+d)/2 positive dihedral contributions and (N−d)/2 negative. The full b sweep closes its phase, and at most five additional b letters give the desired final phase without changing the translations. The additive error bound is therefore 13. Counts now lie between the product-norm box counts at R−13 and R. The hexagonal lattice ball has 1+3R(R+1) points (its shell at k has 6k), and the integer coordinate has 2R+1; multiply by six phases.

## What the two models can see

The exact size law has M(L)∼(9/2)L³. Thus in a minimum graph-ball model the named ball occupies a fraction tending to **1** of the whole finite group. Yet if all partial products are required at the same radius, the fraction tends to **8/27**. The extra finite volume buys three-segment consistency, not a more faithful local graph. This is a quantitative version of the repository's distinction between reading a marked boundary and gluing the operation across it. Neither finite approximation is a reduction to stabilization for a single explicit finite table.
