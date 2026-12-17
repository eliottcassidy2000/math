# First nonproduct minimizers in the marked full-cube Pascal code

The [marked-apex staircase](https://github.com/eliottcassidy2000/math/blob/ed5c61ef6f0f9cd2d58b568cd9441710bc441f99/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md) gives minimum truth support 2^(r−j) on the r-cube in the coefficient tier 2^j≤C<2^(j+1). Precisely when do new minimizers appear in that tier?

Let d=2^j, q=3d/2, and 1≤j<r. With constant coefficient 1 and truth weight exactly 2^(r−j):

- Below q coefficients, the only possibilities are the coordinate products Π_(i in S)(1−x_i) with |S|=j.
- With exactly q coefficients, the complete list is
```
Π_(i in S)(1−x_i) · (1−x_u−x^T),
|S|=j−1, u outside S, nonempty T disjoint from S∪{u}.
```
Here x^T is one monomial, not a sum. This list holds over any field, and factor and support roles are actual marked cube coordinates. In particular one extra coefficient cannot change the minimizing shape for j≥2, and the first threshold is farther than one extra once j≥3.

Putting k=r−j+1, the number of first-threshold nonproduct minimizers is exactly
```
binom(r,j−1) · ( k(2^(k−1)−1) − binom(k,2) ).
```
For example width 128 in tier j=3 has 1,365 such polynomials at exactly 12 coefficients and 16 nonzero outputs. This is about the binary contact code when specialized to F₂; it does not lift a collar to consecutive primes.

## One split proves both rigidity and classification

The displayed polynomials have the stated coefficient count. On the subcube where the product factor is nonzero, the singleton u pairs evaluations with/without that bit. Exactly one of the pair is nonzero because x^T is 0 or 1. The two maximal monomials identify S by intersection. If T is itself a singleton, the roles of u and T can be swapped; these are the only double counts, which proves the formula.

For necessity split on a variable b. Write the polynomial as a+x_b c, with coefficient counts A,B. The outputs on the two half-cubes are the value vectors u_0 of a and v_0 of a+c. Put target H=2^(r−j). We use induction on r; the edge tiers j=0 and j=r are the constant and the single nonzero value at the all-zero input, respectively, so have no competing shapes.

**Noncancelling upper constant.** The upper and lower value counts both need at least H/2 by the staircase, so both attain that minimum. Use the classification on the half-cube at the same tier. If the lower is already nonproduct, A=q forces B=0. If both are products on distinct j-sets, their support difference alone has at least d terms, so A+B≥2d>q. If they are the same product then B=0. The remaining case has lower product and upper at the first nonproduct threshold. Since A=d and B≤d/2, the lower's support must be contained in the upper support, and their common coefficients agree.

By the inductive form the upper support consists of a core on j−1 free coordinates and two translated copies of it at disjoint nonempty masks, one a singleton. A coordinate j-product contained in it must use the entire core and exactly one of the two shifts that is a singleton: no member can use both shifts, and a nonsingleton cannot supply an individual variable. Consequently the difference c consists of the other translated copy with its sign. The new bit b adjoins to that other shift, leaving the retained singleton as one shift. This is the displayed form. The situation j=r in the half-cube merely uses its edge-tier uniqueness.

**Cancelling upper constant.** If A<d, the lower by itself needs at least H outputs, so v_0 is identically zero. Then c=−a, and the bound on 2A is exactly the same threshold on the half-cube in tier j−1. Multiplication by (1−x_b) lifts its classification. Otherwise A≥d and B≤d/2. The coefficient vector c has a nonzero constant. Its truth support is at most H (its truth vector is v_0−u_0), so the staircase forces B≥d/2. Thus A=d and B=d/2. The sharper lower-budget classification forces c to be minus a product on j−1 coordinates. Moreover u_0 and v_0 have disjoint support; otherwise the difference could not have H nonzero values. They vanish off the subcube supporting c.

A multilinear polynomial whose values vanish whenever any of those j−1 selected coordinates is one is divisible, in multilinear form, by the same product. This follows from the two evaluations on each coordinate: the coefficient slices are negatives. Hence a is that product times a two-term polynomial on the remaining variables, with constant coefficient one. Disjointness of u_0,v_0 forces its two possible values on the subcube to be 0 and 1, so the term is −x^T. This gives the formula with b as the singleton shift. All arguments keep the same marked apex; no averaging or independence is assumed.
