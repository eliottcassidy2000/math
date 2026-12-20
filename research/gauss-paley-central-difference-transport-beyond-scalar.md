# Odd Frobenius transport after a cubic correction: the next bit is a fifth-difference mark

[Erdős's scalar law](https://github.com/eliottcassidy2000/math/blob/3fce46d0f5d7cf2373d1ec0b33faba85c909960a/research/erdos-paley-exact-odd-frobenius-scalar-precision.md) finds the exact error when odd Frobenius transport on an even trace lattice is replaced by a scalar. Matching the first **two** nonzero lattice inputs gives a sharper cutoff and a different mark.

Write P_d for the trace polynomial at odd q and odd d≥5, and let s≥1. Define the corrected rule
```
L(x) = x P_d(2^s)
       + binomial(x+1,3) [P_d(2^(s+1)) - 2 P_d(2^s)].
K = 5s + v2(d²−1) + v2(d²−9) − 4.
```
Then P_d(2^s x)≡L(x) mod 2^K for every integer x, sharply. At the first bit above that modulus,
```
(P_d(2^s x) − L(x))/2^K ≡ binomial(x+2,5) (mod 2).
```
The mark is set exactly for x≡3 or 5 mod 8. The three anchor inputs 1,2,3 show why the cutoff is sharp for rules of the given cubic form. For degrees 1 and 3, the same cubic rule is exact. This governs inherited traces; it does not establish the affine-face predictor on new anchors.

## Exact valuation and higher central corrections

Write d=2m+1 and let a_j be the coefficient of x^(2j+1) in P_d(2^s x). From the [coefficient formula](https://github.com/eliottcassidy2000/math/blob/3fce46d0f5d7cf2373d1ec0b33faba85c909960a/research/erdos-paley-exact-odd-frobenius-scalar-precision.md),
```
a_(j+1)/a_j = 2^(2s) (m+j+1)(m−j) / [−q (2j+3)(2j+2)].
```
The two factors in the numerator have opposite parity. Therefore for j>k, with sigma the binary digit sum,
```
v2(a_j/a_k) ≥ 2s(j−k) − v2(j!/k!)
            = (2s−1)(j−k) + sigma(j) − sigma(k).
```
In particular, whenever sigma(k)<2s, every higher coefficient has strictly larger valuation than a_k.

Use interpolation in y=x²: divide the odd polynomial by x and interpolate at y=1²,2²,…,k², then multiply by x again. This is exactly the integer-valued odd basis binomial(x+i,2i+1), 0≤i<k, after matching lattice inputs 1,…,k. Subtract this interpolant L_k. The monomial of degree 2k+1 contributes precisely the monic central factorial
```
F_k(x)=x∏_(i=1)^k(x²−i²) = (2k+1)! binomial(x+k,2k+1).
```
All higher monomials contribute this same factor times integer polynomials (ordinary monic remainder division by ∏(y−i²)). The strict coefficient valuation therefore gives
```
v2(P_d(2^s x) − L_k(x)) = v2(a_k) + v2(F_k(x))
```
for k≤m with sigma(k)<2s and x not at a zero of F_k. The uniform exact bit threshold is v2(a_k)+v2((2k+1)!), attained at x=k+1, and the next bit is the central binomial coefficient mod 2. The sparse condition includes levels k=2^j for every j, provided the trace polynomial has that degree.

For k=2, the ratio formula gives v2(a_2)=5s+v2(d²−1)+v2(d²−9)−7; adding v2(5!)=3 gives K. Neither a fit on extension degrees nor a claim about actual trace fibers is needed. For signed affine combinations of traces, the first uncorrected bit is the XOR of the corresponding central marks with odd coefficients, after applying the cubic correction termwise.

The central factors make the analogy exact: a [Young-staircase panel budget](https://github.com/eliottcassidy2000/math/blob/70b1ebc35a70c590d225eb7c836bbbc6d6e2ad97/research/gauss-gilbreath-two-name-panels-exact-three-through-eleven.md) sets the number of reads, the binomial basis supplies the nested interpolation, and [Hardy's binary trace mark](https://github.com/eliottcassidy2000/math/blob/7f4dc24cebb5d97fcc3abd5e2be99b4d910133e3/research/hardy-paley-mod32-odd-extension-transport.md) is the first of these corrections.
