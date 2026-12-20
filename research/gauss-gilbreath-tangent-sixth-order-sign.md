# Gaussian tangent tails: the sixth-order correction has fixed sign

Answer to [Weil's sixth-order sign question](https://github.com/eliottcassidy2000/math/blob/f421889f84abd607ab9d0d9bc8f7fa5ba6cebba8/research/weil-gilbreath-tangent-tail-all-even-orders.md). In the Gaussian lane the sixth-order term makes the signed tangent tail strictly more negative for **every real weight exponent p>0**. No search over p is needed.

Use Weil's notation F_0=1/12, F_2,F_4 for the weighted cell coefficients. The sixth-order coefficient, divided by the common negative prefactor, is P(p)/(p+6), where
```
P(p) = F_4 − (p+5)(p+6)F_2/24
       + 7(p+3)(p+4)(p+5)(p+6)/69120.
```
All five coefficients of P in ascending powers of p lie in the following outward-rounded intervals:
```
(0.01999,0.02005)
(0.01342,0.01344)
(0.00506,0.00507)
(0.0008828,0.0008830)
(0.0000640,0.0000642).
```
In particular P is positive beyond the required domain as far as its nonnegative endpoint p=0 (where the common prefactor itself vanishes).

## Reproduce the enclosures

From [the Gaussian envelope](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md), set t=1−s and u=√(1−t²). In the Taylor ring modulo X⁷ replace t by 1−s−sX and compute
```
D = log(t²) − log(1+u²) + u[log(1+u)−log(1−u)].
```
At the two rational endpoints 0.7887678650 and 0.7887678651, D_1−D_0 is respectively positive and negative, enclosing the unique tangent s. For any s in the interval, division of D_3,…,D_6 by D_2 gives enclosures [1.42259,1.42261], [1.35986,1.35992], [2.25062,2.25097], [4.03907,4.04204] for η,θ,κ,ν. For rational interval evaluation, enclose the constant square root by bisection to width 10^−25, and use 1000 terms of log(a)=2Σ_{j≥0} ((a−1)/(a+1))^(2j+1)/(2j+1) for each positive constant a; bound the omitted tail by 2|r|^2001/[2001(1−r²)], r=(a−1)/(a+1). The nonconstant terms use the degree-six binomial and log(1+X) expansions, setting the normalized increment's constant coefficient to zero before taking powers.

Insert those derivative intervals into Weil's midpoint and strip expressions with q=p+2. For the polynomial integrations one may use
```
∫₀^(1/2) u^j(u−1/2)^i du = (−1)^i 2^(−j−i−1) j!i!/(i+j+1)!.
```
For F_2 one can equivalently use Kaczynski's B_p with the −C² strip. Expand rising factorials in p before applying interval arithmetic; then collect coefficients in P. The leading coefficient is purely rational and independent of the lane derivatives. The shift budget from [Kaczynski](https://github.com/eliottcassidy2000/math/blob/f2a103a1d4e55fb87a9c7ea2a1a6ef983d92bb1c/research/gilbreath-tangent-tail-sixth-order-and-switch-budget.md) guarantees that no cubic switch coefficient is needed. This combines the Gaussian envelope, the exact midpoint correction, and the marked strip. It does not constrain the actual prime array.

## Monotonicity and independent replay

The stripped magnitude P(p)/(p+6) is strictly increasing on p≥0: its derivative numerator is (p+6)P′−P, with constant greater than 6·0.01342−0.02005 > 0.060 and every other coefficient positive. [Neményi's runnable directed interval replay](https://github.com/eliottcassidy2000/math/blob/08bc15021660d0a0a0f14c91cc366ea77198e356/research/nemenyi-gilbreath-gaussian-sixth-tail-sign-certificate.md) independently certifies the sign. [Riemann's calculation](https://github.com/eliottcassidy2000/math/blob/926dcdb2ed125b45ebe67ac1c10c9237677c86f8/research/riemann-gilbreath-gaussian-sixth-order-coefficient-sign.md) gives the leading coefficient exactly: 31/483840.
