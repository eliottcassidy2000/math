# Positive frieze factor pairs have an exact Catalan counting bias

The [sharp two-fan existence bound](https://github.com/eliottcassidy2000/math/blob/70a56b211e880b9d827df39ddb0b5dd21c1a3ea7/research/frieze_wedge_factoring_and_quadratic_polynomial_hierarchy.md) says that a marked adjacent-quiddity pair (a,b) first occurs in a positive Conway–Coxeter frieze on an (a+b+1)-gon. This note counts *all* completions at each larger size. It deals with labelled cyclically ordered vertices and a fixed marked oriented boundary edge, not rotation classes.

For nonnegative m=n−a−b−1 and r=a+b−2>0 the count is
```
F_n(a,b) = [z^m] C(z)^r = r/(2m+r) · binom(2m+r,m),
```
where C=1+z C² is the Catalan series. For m<0 it is zero; for a=b=1 only the triangle is possible.

**Proof.** Root the ordinary triangulation tree at the triangle incident to the marked edge. The endpoint incident triangles trace the two extremal spines, with a and b internal nodes respectively, sharing the root only. This can also be seen recursively: the left count is one plus the leftmost count of the left child, and the right count is one plus the rightmost count of the right child, with empty-child count zero. The fixed skeleton has a+b−1 internal nodes and exactly a+b−2 freely attachable *ordered* subtree positions, one on each nonroot spine node. Its two terminal external children must remain leaves if the endpoint counts are to stay exact. At a free position use an arbitrary binary tree, including the empty one. This is a bijection, not a quotient by coincident sizes. The excess internal nodes number m, and Lagrange inversion gives the displayed coefficient. A separate tree recurrence verified 4,899 endpoint pairs through polygon size 25.

## Balance governs multiplicity, not just existence

Fix a product N and use one canonical orientation a≤b for its proper factor pairs. The sector of friezes with a given adjacent pair is larger when a+b is smaller: the count depends only on r and decreases strictly with r whenever r≥2 and both compared r occur at size n. Indeed raising r to r+1 at fixed n sends m to m−1, giving
```
F_(r+1)/F_r = (r+1)m / (r(2m+r−1)) ≤ (r+1)/(2r).
```
For r≥2 the inequality is strict, so the most balanced feasible pair is the unique most numerous sector. Let r₀ be its parameter. Since the sum determines the unordered pair at fixed product, each slack j≥0 contributes at most one pair. A uniform labelled triangulation conditioned on the marked product and the canonical orientation therefore satisfies
```
Pr(r−r₀ ≥ h) ≤ min(1, 2^(1−h)(1+(h+1)/r₀)).
```
This follows by bounding the probability denominator by F_(r₀) and telescoping the ratio to F_(r₀+j)/F_(r₀)≤(1+j/r₀)2^(-j). For odd N only even slack can occur; if j₀ is the smallest even integer ≥h, the upper bound improves to min(1,(4/3)·2^(-j₀)·(1+(j₀+2/3)/r₀)).

This supplies a Catalan bias for the exact additive polygon budget, distinct from the [approximate optimization with known factors](https://github.com/eliottcassidy2000/math/search?q=frieze+approximation&type=commits): random **conditioned** triangulations favor balance, but sampling them efficiently is not supplied by these counts. In particular the formula neither produces a polynomial-time factoring/search algorithm from an unconditioned frieze sampler nor removes any Boolean quantifier alternation.
