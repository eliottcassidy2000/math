# The dyadic pair overlap has an exact Fibonacci and 5-primary Smith law

The [one-stencil inverse](https://github.com/eliottcassidy2000/math/blob/bb7b000d06eb8bcd577684b3e9b106a6d1e3718e/research/rule90-dyadic-multiway-one-stencil-inverse.md) describes the binary side and the last half-shift factor. In the two-cone case we can read the **integer** cokernel of a single stencil and the complete 5-primary cokernel of the entire stack.

Write (N=2^r), (r\ge1), and (F(z)=3+z+z^{-1}). For an even cycle of length (n) the cokernel of (F) is
```
Z/Fib(n)  ×  Z/(5 Fib(n)).
```
In the cyclic polynomial presentation, multiplying the relation by the unit z identifies the quotient with Z[z]/(z²+3z+1,z^n−1); the quadratic order has basis (1,z), and multiplication by z has matrix M=[[0,−1],[1,−3]]. The quotient therefore has presentation M^n−I. For n=2h, multiply by the unimodular M^(-h) to get M^h−M^(-h). Since M+M^(-1)=−3I, the integer recurrence gives
```
M^h − M^(-h) = (−1)^(h−1) Fib(2h) (M − M^(-1)).
```
This follows by induction from the recurrence for even-indexed Fibonacci numbers, Fib(2h+2)=3 Fib(2h)−Fib(2h−2), including the initial value Fib(2)=1. The fixed matrix M−M^(-1)=[[3,−2],[2,−3]] has entry gcd one and absolute determinant five, so its Smith factors are 1 and 5. In particular the golden recurrence gives an exact integral cokernel, not just a spectral analogy.

Now set A_m=∏_(j=0)^(m−1) F(z^(2^j)) on the same dyadic N-cycle. Its **entire 5-primary cokernel has order 5^E**, where
```
E = Σ_(j=0)^(m−1) min(2^j,N)
  = 2^m−1                           if m≤r,
    N−1+(m−r)N                     if m≥r.
```
For j<r the factor splits into 2^j cycles of even length N/2^j. Each contributes exactly one factor of 5: no Fibonacci number Fib(2^a) is divisible by 5 (this follows by iterating the Fibonacci recurrence modulo 5, or using the order-20 period and its zero positions, the multiples of five). For j≥r the factor has wrapped to 5I and contributes N to the valuation. Thus det(A_m) has valuation E.

Keeping the first vanishing scale of each root splits that determinant valuation into individual Smith factors. Over a finite unramified extension of Z_5 splitting z^N−1, the Fourier matrix is invertible integrally: its inverse divides only by N, a 5-adic unit. At a root ζ of exact order 2^a (including ζ=1 with a=0), for j<a the factor is a 5-adic unit, since its reduction is zero only when ζ^(2^j)=1. For j≥a it equals 5. Hence that root contributes precisely one elementary divisor 5^max(m−a,0). Extension is faithfully flat and does not change the valuations or their multiplicities in a Smith diagonal over Z_5. Therefore the complete law is:
```
one copy of Z/5^m;
for each 1≤a≤min(r,m−1), exactly 2^(a−1) copies of Z/5^(m−a).
```
No other 5-primary factors occur. At side eight and m=4, the exponents are 4,3,2,2,1,1,1,1. Their sum is 15, matching the direct determinant. The dyadic side is invertible at all powers of two even where this fifth-digit ledger is nontrivial. The theorem concerns only the pair-overlap convolution, not a Gilbreath height bound.
