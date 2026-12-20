# The sixth-order tangent tail needs no cubic switch correction

The independent parity proofs by [Euler](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md), [Gauss](https://github.com/eliottcassidy2000/math/blob/81d4a30b26ad9b035e473dec5cd0b3ddb73156c2/research/gauss-gilbreath-tangent-tail-all-order-parity.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/ed5bca69173d60df6c432d41ede2082a1129155c/research/shannon-gilbreath-tangent-tail-even-orders.md) remove all odd relative orders. A stationarity rule now computes the next even coefficient without solving for the next switch coefficient. In general switch-location errors enter **quadratically**, so one may stop the boundary expansion earlier than the bulk expansion.

Write n=k+1/2, h=1/n, u∈[0,1], b=p+2 and use the same analytic left and right branches as in the cited parity proofs. Put a_r=−s^r Δ^(r)(s)/r! for r≥2. Expand the left branch *with the dimensionless weight included* as Σ P_l(u) h^l. Its coefficients are the finite polynomials
```
P_l(u) = Σ_(r=2)^(l+1) a_r u^r
         Σ_(i+j=l−r+1) binom(r+i−2,i) 2^(−i)
           binom(−b,j) (u−1/2)^j.
```
This follows by multiplying the Taylor expansions of the local loss, (1−h/2)^(1−r), and the external weight. The weighted right branch has coefficient (−1)^(l+1) P_l(1−u). Thus the nominal midpoint integral gives 2∫₀^(1/2)P_l for odd l. The actual moving switch is 1/2+C h+O(h³), with C=−P₂(1/2)/a₂. The dimensionless true cell integral I(h)=l₁ h+l₃ h³+l₅ h⁵+O(h⁷) has exact coefficients
```
l₁ = a₂/12,
l₃ = 2∫₀^(1/2) P₃(u) du − a₂ C²,
l₅ = 2∫₀^(1/2) P₅(u) du
       + C³ P₂''(1/2)/3 + C² P₃'(1/2) + 2C P₄(1/2).
```
The first two recover [the fourth-order calculation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md).

To see why the third coefficient uses no cubic displacement, write w=u−1/2. On the strip the left-minus-right difference starts as
```
2a₂ h w + h²[2P₂(1/2)+P₂''(1/2)w²]
          +2h³P₃'(1/2)w+2h⁴P₄(1/2).
```
The remaining terms integrate to order h⁷ at the odd switch. Integrating to C h gives the displayed formula. Replacing C h by the true strip endpoint changes the integral by only O(h⁷): the left-minus-right difference vanishes at the true switch and has derivative O(h) there, so a boundary error O(h³) costs O(h·(h³)²). More generally truncating the odd switch after h^(2m−1) costs O(h^(4m+3)) in the cell integral. This is the marked-boundary version of the envelope principle, and gives a reusable budget for coefficient computations.

## Signed sixth-order tangent tail

For the tail starting at D=sk, multiply coefficients by the cell factor −p(p+1)s^(−p−1)n^(−p−2) and sum. The exact coefficient of k^(−p−6) is
```
−p(p+1)s^(−p−1) [
   l₅/(p+6) − (p+5)l₃/24
   + 7(p+3)(p+4)(p+5)l₁/5760 ].
```
The three terms are respectively the cell's fifth-order coefficient, the first midpoint correction to its cubic coefficient, and the second midpoint correction to its linear coefficient. In the last step use B₂(1/2)=−1/12 and B₄(1/2)=7/240 in centered Euler–Maclaurin. The next error after this term is O(k^(−p−8)) by the all-orders parity law.

Keeping the switch only to the precision required by its vanishing first variation is analogous to the [common marked minor](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), the [quadratic cost of the even projection](https://github.com/eliottcassidy2000/math/blob/684598254fe4869917aa5db18ce6208d8ba291df/research/euler-gilbreath-omission-even-projection-testing-bound.md), and the [finite-bank rounding switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). This is a Gaussian model coefficient calculation, not a statement about prime data.
