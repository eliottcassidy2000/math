# A sharper four-use cutoff for the pooled live-prime bank

The [signed-cofactor larger sieve](https://github.com/eliottcassidy2000/math/blob/e21ef408b48c0a8f70c087ee6efbab3ba7ae4719/research/ramanujan-pooled-chowla-live-prime-multiplicity-larger-sieve.md) shows that a single live prime cannot appear in four pooled rows when q>T^(5/2), where T=(2X+2)/Y. Optimizing the determinant rather than bounding each difference separately lowers the four-use cutoff to
```
q < c₄ T^(5/2),   c₄ = ((3/7)^(3/2)/196)^(1/4) ≈ 0.194511 .
```
Here c₄ is sharp **for this real Vandermonde optimization and uniform 2-adic bound considered separately**. This is not an assertion that a prime, integral cofactor bank, and odd modulus can jointly attain that constant, nor is it an estimate for deterministic Liouville.

## The exact real extremum with zero fixed

For the five nodes 0,c₁,c₂,c₃,c₄ in [−1,1], the largest absolute Vandermonde is uniquely attained, up to reordering, on
```
−1, −sqrt(3/7), 0, sqrt(3/7), 1.
```
First take points on both sides of zero. The extreme negative and positive points can be pushed outward to −1 and +1, respectively: every distance involving that extreme increases. A configuration all on one side cannot maximize, since reflecting one of its nonzero points increases each distance from it to the other nonzero points and preserves its distance to zero. If both remaining interior points are on the same side, reflecting one increases their mutual distance and preserves the product of its distances to the three fixed nodes −1,0,1. Thus an extremizer has interior points −u and v with 0<u,v<1.

The product is 2uv(u+v)(1−u²)(1−v²). Its logarithm is strictly concave on (0,1)²: log u and log v are strictly concave, log(u+v) is concave, and log(1−u²), log(1−v²) are concave. By symmetry the maximizer has u=v. The one-variable expression is 4u³(1−u²)², with unique maximum at u²=3/7. The value is (64/49)(3/7)^(3/2).

## Arithmetic substitution

For four appearances of p>Y with p∤q, use the previous note's four distinct signed odd cofactors c_i and the added zero. Each prime power in odd q has only two possible classes for the five nodes, hence at least four colliding pairs. Therefore q⁴ divides their integral Vandermonde. Among the four odd nodes, strip one factor of 2 from all six differences. The residual Vandermonde of the four integers (c_i−1)/2 is divisible by 1!·2!·3!, by expressing its determinant using integer binomial coefficients. This gives a further factor of 4 in the even part, hence the guaranteed 2⁸. It is sharp as a uniform 2-adic divisibility bound on four odd nodes: use c_i=1,3,5,7. Since zero has odd distance from each cofactor, it introduces no more twos. As q is odd,
```
q⁴ ≤ |V|/2⁸ < T¹⁰ · (64/49)(3/7)^(3/2) / 256 .
```
The strict inequality is because each |c_i|<T. This proves the claimed cutoff. For q at or above it, the [weighted read-k bound](https://github.com/eliottcassidy2000/math/blob/4aae7694f41c0eb2ada2bb63958e86ca7f53640b/research/twin-chowla-read-two-concentration-without-rough-row-cap.md) can use k=3 on the entire pooled bank without a cap on the number of live coordinates per row. The exponent is unchanged; the improvement is the exact geometric constant in this determinant method. It keeps the signs and the distinguished zero, much as the [reflected Pascal strip](https://github.com/eliottcassidy2000/abstract-structures/blob/832f3aa5c14d5379080398e73e704ec3802fda3e/research/gilbreath-two-pintz-collars-exact-collision-and-pascal-parity.md) keeps two signed endpoint measurements until the central collision. That is an analogy, not a transfer to prime-gap control.
