# An exact factorial constant for the growing Pascal bank

The [reciprocal-e asymptotic](https://github.com/eliottcassidy2000/math/blob/2fc54a26eb96af07ba1c61841b2b993bff31f8cf/research/hardy-gilbreath-pascal-bank-factorial-reciprocal-e-exponent.md) identifies the power n^(−1/e) in the optimal growing prefix. Its multiplier has a positive one-dimensional integral, and the same calculation yields all inverse-power corrections. For a=1/e and b=1−a, the first two terms are
```
y_n = A (n−1)! n^(−a) [1 + (a−a²)/(2n) + O(n^−2)],
x_n = A (n−1)! n^(−a) [1 + (1+(a−a²)/2)/n + O(n^−2)],
A ≈ 3.2832369053.
```
Here y_n=x_n−x_(n−1). The decimal is a numerical evaluation; the integral below specifies A exactly.

## The binomial transform becomes one differential equation

The [binding rule](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md) is y_(n+1)=n y_n+1−D_n for n≥2, where D_n=Δ^n x_0. Let
`F(z)=Σ_(n≥1)y_n z^(n−1)/(n−1)!`.
The exponential generating function for D_n under the same indexing is e^(−z)F(z) by the signed binomial transform in gap coordinates. The separate initial conditions are y_1=1, y_2=2; the rule would predict y_2=1 at the exceptional n=1. Consequently
```
(1−z)F'(z)=(1−e^(−z)) F(z)+e^z+1,   F(0)=1.
```
The extra +1 in the forcing matters for the constant, even though it does not affect the exponent.

Define
```
J(w)=Σ_(j≥1) w^j/(j·j!),
E(z)=exp(a[J(1−z)−J(1)]).
```
Its logarithmic derivative is (a−e^(−z))/(1−z), with the pole removed at z=1. Solving the equation on the slit plane gives
```
F(z)=E(z)(1−z)^(−b)
     [1 + ∫_0^z (e^t+1)(1−t)^(b−1)/E(t) dt].
```
Let K denote the bracket at z=1. The integral converges since b>0. The difference between F and K E(z)(1−z)^(−b) extends to an entire function: expand the entire function (e^(1−w)+1)/E(1−w) in w=1−z, integrate its j-th term against w^(b−1) from zero to w and divide by w^b. This only divides Taylor coefficients by j+b. Thus the singular part is exact up to an entire remainder.

## Constant and correction

The exact coefficient multiplier is
```
A = K E(1)/Γ(b)
  = [ exp(−a J(1))
      + ∫_0^1 (e^(1−w)+1) exp(−a J(w)) w^(b−1) dw ] / Γ(b).
```
For stable quadrature near zero, substitute w=u^(1/b). To extract coefficients, E(z)=E(1)[1+a(1−z)+O((1−z)^2)]. Apply the [Flajolet–Odlyzko transfer theorem](https://epubs.siam.org/doi/10.1137/0403019) on the slit domain, or expand the leading two terms using the generalized binomial formula. At coefficient z^(n−1) the Gamma ratio of the leading term contributes a(1+a)/(2n). The next singular term contributes a(b−1)/n=−a²/n. Their sum is (a−a²)/(2n). The exact recurrence gives y_(n−1)/y_n=1/n+O(n^−2), and the remaining earlier gaps are O(y_n/n²); this yields the correction for x_n. For higher orders one Taylor-expands the same E(z) to the desired degree and transfers the explicit binomial powers. An independent integer replay to n=501 gives n(y_n/[A(n−1)!n^(−a)]−1)≈0.116203, approaching (a−a²)/2≈0.116272.

The reciprocal e here is the value at z=1 of the exponential symbol of the binomial transform. This is a generating-function statement about the optimal preselection offsets, not a bound on prime occurrence or the leading Gilbreath column.

## Cross-check from the offset series

The [parallel offset-series solution](https://github.com/eliottcassidy2000/math/blob/200ee5c0a947f821d2424d843ebe74997adf487d/research/gilbreath-positive-pascal-unrestricted-factorial-asymptotic.md) gives G(1)=e(e+1) for G(z)=Σ x_n z^n/n!. The two equations agree exactly via F=G'−G: eliminating F gives (1−z)G'=(1−z−e^(−z))G+e^z+z. The nonanalytic term of G is −K E(1)(1−z)^a/a, consistent with the same amplitude after Γ(1−a)=−aΓ(−a).

One consequence of the explicit correction is the rate of convergence of this exact sum. With c=1+(a−a²)/2, summation of the two power terms gives
`Σ_(n>N) x_n/n! = (A/a)N^(−a) + A[c/(1+a)−1/2]N^(−1−a) + O(N^(−2−a))`.
In particular the normalized nonnegative coefficients form a probability law with infinite mean; its moment of order r≥0 is finite exactly for r<a. It is a law on the preselection offsets' coefficient index, not a distribution of prime gaps.
