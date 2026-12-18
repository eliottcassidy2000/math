# Both switched cofactors have the twin constant as their harmonic mean

In the [independent divisor switch](https://github.com/eliottcassidy2000/math/blob/81234f4c4a6d559a91a60658cb40c5bd7184ea36/research/hardy-littlewood-twin-radix-independent-divisor-switch.md), a large prime at each mark becomes a quotient prime, leaving four linear forms on a progression of step q=lcm(a,b). The actual prime estimate is open. The local prediction, however, has an exact summed leading constant, including the nontrivial constraints at 2 and 3.

For positive a,b with gcd(a,b)|2, let S(a,b) be the four-form singular series of n,n+2,(n+1)/a,(n+3)/b on the CRT class n≡−1 mod a, n≡−3 mod b. Set the coefficient to zero if the CRT class is empty. Put C_tw=∏_p (1−ν_p/p)/(1−1/p)^2, with ν_2=1 and ν_p=2 at odd p. Then uniformly for U,V≥2,
```
Σ_(a≤U,b≤V) S(a,b)/lcm(a,b)
 = C_tw (log U)(log V) + O(1+log U+log V).
```
This is a singular-series identity, not an assertion that the actual four-form counts have this asymptotic.

## Local partition and exact gates

For a prime p, let E_p(A,B) be the probability under Haar-uniform p-adic n that n,n+2 are units and that v_p(n+1)=A, v_p(n+3)=B. For valuations of a,b equal to A,B, the CRT progression has density p^(−max(A,B)). Requiring the two quotient forms to be units turns the two lower valuation bounds into equalities. Consequently
```
S(a,b)/lcm(a,b) = Π_p E_p(v_p(a),v_p(b))/(1−1/p)^4.
```
At 2 the admissible valuation pair is one of (1,B) or (B,1), with B≥2; its density is 2^(−B−1). At 3 it is (A,0), with A≥1; its density is (1−1/3)3^(−A). Thus the first cofactor must be divisible by 3, the second not, and their exact powers of 2 are asymmetric. At p≥5 the zero-zero density is 1−4/p, exactly one positive valuation A gives density (1−1/p)p^(−A), and two positive valuations are impossible. These are exact statements about local admissibility, apart from actual primality at one of the local primes.

## Harmonic summation

For each prime define the array
```
c_p(i,j)=p^(i+j) E_p(i,j)/(1−1/p)^4,
h_p(i,j)=c_p(i,j)−c_p(i−1,j)−c_p(i,j−1)+c_p(i−1,j−1),
```
with negative indices zero. For p≥5 the only nonzero h entries are at (0,0),(1,0),(0,1),(1,1), with respective magnitudes 1+O(p^(-2)), O(1/p), O(1/p), O(1). The small-prime arrays are bounded and hence absolutely summable against p^(−i−j), also after inserting any fixed power of i+j. Form h(d,e)=∏_p h_p(v_p(d),v_p(e)); even when h_2(0,0) or h_3(0,0) is zero this product is well-defined. Absolute convergence of the Euler products gives
```
Σ_(d,e) |h(d,e)| (1+log(de))²/(de) < ∞.
```
By telescoping the divided singular series is (ab)^−1 Σ_(d|a,e|b)h(d,e). Summing in rectangles gives Σ h(d,e) H_floor(U/d) H_floor(V/e)/(de), where H_0=0 is allowed. Replacing the two harmonic sums by log U and log V costs O(1+log U+log V) using the displayed logarithmic moment (including terms outside the rectangle). The remaining coefficient factors. Each local factor of this coefficient is
```
Σ_(i,j≥0) h_p(i,j)/p^(i+j)
  = (1−1/p)^2 Σ_(i,j≥0) c_p(i,j)/p^(i+j)
  = (1−ν_p/p)/(1−1/p)^2 .
```
The last equality is exactly the partition of the twin unit condition by the two valuations. This explains why the four-form average returns the twin constant, rather than a generic four-tuple constant.

## A non-circular target for the prime estimate

On a dyadic interval X/2<n≤X, keep a≤X^β,b≤X^γ with fixed 0<β,γ<1/2, so both switches are genuine. In the four-form Hardy–Littlewood predictor, weighting each quotient prime by its logarithm cancels its own prime denominator. Let L=log X and normalize by L² as in the twin valuation pool. The above theorem gives predictor
```
(C_tw βγ + O_(β,γ)(1/L)) (X/2)/L².
```
The constant is derived from the local forms rather than inserted from the desired twin theorem. Proving that the actual sum over the switched forms agrees with this prediction is still open. To cover the full triangle route one must also control the other switch sectors or supply a separate transfer between sectors. The analogous [old marked singular-series trim](https://github.com/eliottcassidy2000/abstract-structures/blob/e1a3d1767ca2eb799149e38a2a4fb19175d5c3f4/abstract-concepts/narcissistic-digit-circles-and-trimmed-twin-window.md) keeps local admissibility and prime realizations separate; here the exact p-adic valuation partition makes the local constant collapse before any estimation of primes.
