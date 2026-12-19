# A degree-independent height cutoff for rational Pollock formulas

This sharpens [Hadamard's no rational pinned section](https://github.com/eliottcassidy2000/math/blob/48f91d9a114611839b7529d37f95fe8ab4888017/research/hadamard-pollock-no-rational-integral-pinned-section.md). Let f=P/Q have integer coefficients of absolute value at most H≥1 in both P,Q, in any degrees and in a specified presentation. Let x be a positive integer with Q(x)≠0 and f(x) an integer in [1,2x]. If x>16H²+1, then **at that input f equals its affine polynomial part**. The threshold is independent of the degrees. Its H² order is sharp for suppressing a nonzero contribution from the proper rational part. This is a quantitative statement about formulas, not about Pollock representations obtained by other mechanisms.

Allowing zeros of the proper numerator is important: the theorem does not assert that the given function must be affine as an identity. Rather, past the threshold it represents exactly the same index as an affine function.

## Proof

If a polynomial of coefficient height H has nonzero leading coefficient a and degree q, after division of its evaluation at x by x^q the tail has absolute value at most H/(x−1). At x>4H+1 this is at most |a|/4. Consequently, if d=deg P−deg Q, the ratio is between (3/5)|lead(P)/lead(Q)|x^d and (5/3)|lead(P)/lead(Q)|x^d in absolute value, and has the sign of the leading-coefficient ratio. The band [1,2x] forces d∈{0,1}: d≤−1 makes it less than one, and d≥2 makes it greater than 2x. Take the denominator leading coefficient a positive, changing both signs if needed. For d=1 the numerator leading coefficient c is positive and c≤4a.

If the degrees are equal, write R=aP−cQ, of degree <q and coefficient height at most 2H². As f(x) is integral, Q(x) divides R(x). But |R(x)|/|Q(x)|≤(8/3)H²/[a(x−1)]<1, so R(x)=0.

If the numerator is one degree higher and q≥1, let b be its x^q coefficient and e the denominator's x^(q−1) coefficient. Set v=ab−ce. Then
```
R=a²P−(ac x+v)Q,   deg R<q,   |v|≤5aH.
```
Each coefficient of R is at most 10aH² in absolute value: the three contributions are bounded by a²H, acH and |v|H. The same geometric-series estimate gives |R(x)/Q(x)|≤(40/3)H²/(x−1)<1. Again Q(x) divides R(x), hence R(x)=0. For constant Q there is no proper remainder and the same degree restriction gives the result.

For sharpness, for every integer H≥2 take f(x)=(x²+1)/(x−H). At x=H²+H+1 the evaluation is the integer x+H+1≤2x, while the polynomial part is x+H. Thus the proper part contributes 1 at input of quadratic size.

## Consequence for the full pinned five-term packet

Write F(x)=(x³−x)/6. Suppose one prescribes its four nonreserved indices by four rational functions of presentation height ≤H and asks for singleton m, total index 5m and target m³. The known pointwise bound on the positive shifted indices is <2m. Once m>16H²+1 all four formulas evaluate to their affine parts ℓ_i(m), with rational coefficients written using integers of absolute value ≤5H² and denominators ≤H². If Σℓ_i(x)−4x is nonzero as a polynomial, m is a root of its numerator after clearing all four denominators. Otherwise the [five-adic pinned affine obstruction](https://github.com/eliottcassidy2000/math/blob/aed63613885b111f7f3f5e61c6a727fbdaa311b8/research/hadamard-pollock-pinned-affine-five-adic-obstruction.md) implies that ΣF(ℓ_i(x))+F(x)−x³ is nonzero. Clearing denominators gives an integer polynomial of degree ≤3 and coefficient height O(H^24): with D the product of the four denominators, D≤H⁸ and all numerator coefficients of Dℓ_i are O(H⁸). Strip any initial power of x, then the positive integer root divides a nonzero constant coefficient. Hence every such witness has m=O(H^24), universally and without a degree bound on the original rational formulas. The exponent 24 for a full packet is only a sufficient cutoff; the sharp quadratic order concerns a nonzero proper correction to a single index.

The statement keeps both singleton and total index fixed. It does not obstruct the [shifted Pell repair](https://github.com/eliottcassidy2000/math/commit/de978b7a70b3d70dd563f03ce2fedeecb70ac1f8), which keeps an auxiliary algebraic parameter and moves the singleton. It also does not turn growing coefficient height into a test for arbitrary target coverage.
