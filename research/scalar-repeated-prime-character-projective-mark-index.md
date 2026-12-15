# Repeated-prime character marks: the first missing interaction

The [C6 character comparison](https://github.com/eliottcassidy2000/math/blob/14c68c1ad334bf58711758770d42a6391ad5f2fb/research/project-zeros-scalar-character-lambda-ring-commuting-frobenius.md) realizes the distinct-prime square. The [maximal face order](https://github.com/eliottcassidy2000/math/blob/039e932e71d16ef65b202cb4cdec2978e1b976c1/research/scalar-face-order-maximal-integral-deletion-frobenius.md) says a repeated prime should cost only one p per face if all one asks for is commuting Frobenius. A rational character ring has an additional constraint when *all* projective marks are kept.

Take G=C_p². Keep the identity value a and one value b_L on each selected line L in F_p². Rational characters are constant on the nonzero vectors of a line. Each nontrivial rational irreducible is indexed by a line K that is its kernel: it is the sum of the p−1 conjugate linear characters, and its value is p−1 on K and −1 elsewhere. (The trivial character contributes an arbitrary common constant.) Therefore, on all p+1 lines, the normalized differences (b_L−a)/p are, up to a global sign, the image of the integer matrix J−I. This matrix has determinant of absolute value p; its image is exactly the vectors whose coordinate sum vanishes modulo p. Indeed (J−I)v has sum p∑v, and the single congruence already has index p.

* On all lines, the rational character order sits in the maximal deletion order with index exactly p.
* On any proper subset of the lines, the omitted value can be chosen to enforce the sum congruence. The restriction of the rational character order is therefore the full deletion order: the only remaining conditions are b_L≡a mod p.
* In the four-mark cube (identity, e1, e2, e1+e2), the p=2 chart has all three nontrivial lines, so its hidden extra parity is real. At every odd p there is an unused direction, which absorbs the congruence, and the same marked restriction is already maximal.

The contrast survives all dimensions. For G=C_p^r with r≥2, use all N=(p^r−1)/(p−1) projective points; rational irreducibles correspond to the N hyperplanes. Their normalized difference matrix A is the complement of point–hyperplane incidence. A row has p^(r−1) entries equal to one; two different rows have overlap p^(r−2)(p−1), by counting functionals nonzero on both independent vectors modulo nonzero scaling. Thus AAᵀ has eigenvalue p^(r−2) off the constant line, and eigenvalue p^(2r−2) on it. The extra index over the maximal deletion order is
```
|det A| = p^(r−1 + (r−2)(N−1)/2).
```
The maximal deletion order here consists of freely chosen differences divisible by p, since every nonidentity line collapses to identity at p and every other rational power map fixes the marked lines. The exact discrepancy measures character constraints stronger than commuting arithmetic Frobenius. This is a scalar character-ring comparison, not a result about the projective interpolation.
