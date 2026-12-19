# All equality cases and the last Smith digit for Boolean moments

[Gauss's Boolean moment lift](https://github.com/eliottcassidy2000/math/blob/72b1013a068e43e8f14d90820b1e7ac61a8c2465/research/gauss-coordinate-hypergraph-boolean-moment-lift.md) is injective on fewer than 2^(d+1) distinct binary labels over every field. At the threshold, the precise geometry depends on the characteristic, and the integer Smith factor can be read off.

Let m=d+1 and test all squarefree moments of degrees at most m−1 on exactly 2^m distinct binary labels S. Call S a **box** if, after choosing m of the coordinates identifying S with the entire m-cube, every other coordinate is constant, a single base bit, or its complement. Coordinate repeats and complements are allowed. The integral moment matrix has the following complete trichotomy:

| S | rank | nonzero Smith factors |
|---|---:|---|
| not an affine m-flat over F2 | 2^m | all 1 |
| affine m-flat, not a box | 2^m | all 1 except the last, which is 2 |
| a box | 2^m−1 | all 1 |

For quadratic moments, this classifies **all eight-label faces**, not just affine-independent ones. Eight labels on a non-box affine 3-flat fail exactly at 2, and by exactly one Smith digit. A box fails in every characteristic. All other eight-label faces lift at every prime.

## Classify a minimum relation over any field

Suppose a nonzero weighted relation annihilates the moments of degrees at most m−1. The support bound says it uses all 2^m points. Some degree-m monomial does not vanish against it, since otherwise the support bound at the next degree would require at least 2^(m+1) points. Project onto the m coordinates of this monomial. The pushed-forward weights annihilate every proper monomial of the m-cube and are not all zero. Thus they are a nonzero scalar times the alternating-sign weights. This follows from the invertible Boolean evaluation matrix of all squarefree monomials, triangular with diagonal one when subsets are ordered by size. In particular every pattern occurs, so the projection is a bijection.

Now let f be another coordinate viewed as a Boolean-valued function on the base cube. It satisfies

    sum over z of (-1)^|z| f(z) prod_{i in I} z_i = 0,   |I| <= m−2.

The tested monomials are independent, and the alternating weighted pairing is nondegenerate. Their annihilator has dimension m+1, exactly the dimension of the affine functions, all of which satisfy these tests. So f is affine over the field in question. In characteristic two this means it is an XOR of selected bits, possibly complemented, giving exactly an affine m-flat. In odd characteristic an affine function taking values only in {0,1} uses at most one variable: after complementing the output, its constant term is zero, every nonzero coefficient is 1, and two such coefficients produce the forbidden value 2. Hence precisely boxes fail in odd characteristic. The converses follow by alternating weights, since substituting affine coordinates into a moment of degree at most m−1 does not increase its degree.

## Read the integral torsion

For a box, the proper base monomials are independent and have a unit rank-(2^m−1) minor, using the base patterns other than all-ones. Every old or additional moment remains a combination of them over the integers. For an affine flat that is not a box, the same unit minor still exists. Select an additional coordinate f that is the XOR of at least two base bits i,j, possibly complemented. The available moment

    f(z) prod_{ell not in {i,j}} z_ell

has degree m−1 as a marked moment. On the remaining two unfixed bits it is their XOR or its complement, so its top alternating coefficient is ±2. Adjoining it to the proper base monomials supplies a full minor of magnitude 2 by the unit determinant of the base evaluation matrix. Full minors vanish mod two, so their gcd is exactly 2. This proves the stated Smith factors. Finally, outside affine flats full rank survives every prime, so all factors are units there.

An eight-label example with last Smith factor 2 is all triples (a,b,c) with an extra bit a XOR b. With the extra bit replaced by a repeated a, the labels instead form a box and permanently lose one rank. These are marked evaluation matrices, not a primal/dual gluing or absolute-shtuka construction.
