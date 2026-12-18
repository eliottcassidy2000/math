# Flatness needs no common base: arbitrary integer jump multipliers

The [common-power mixture](https://github.com/eliottcassidy2000/math/blob/50e08da04680865c57525e932e8e0c7f72b85c6c/research/gilbreath-prefix-mixed-power-jumps-all-orders-flat-rate.md) extends to arbitrary fixed integer multipliers B_i≥2, even 2 and 3 together. Give jump i probability pη_i, with fixed η_i>0 summing to one, and give subtraction probability u=1−p. Write M=max_i B_i, L=log(1/p). The dominant rate λ of the late finite-first-hit tail satisfies
```
λ₀ = 1−p + p Σ_i η_i/B_i,
|λ−λ₀| ≤ exp[−L²/(2 log M)+O(L)].
```
Thus a 50/50 mixture of doubling and tripling among rare jumps gives nominal rate 1−7p/12, with no algebraic-order corrections. The error estimate is one-sided in magnitude only.

## Multivariate power-lattice replacement

Index a coefficient by a multi-index α, and let B^α=∏ B_i^α_i, j_α=B^α−1. At y=uz=e^(−s), put w_i=(pη_i/u)y/(1−y). The first-hit generating function from n is
```
H_n(z)= y^n [Σ_α a_α y^(n j_α)]/[Σ_α a_α].
j_α a_α = −r_(j_α)(s) Σ_i w_i a_(α−e_i),
a_0=1,    r_j(s)=j(1−e^(−s))/(e^(js)−1).
```
This follows by substitution in the first-hit recurrence using j_α=B_i j_(α−e_i)+(B_i−1). Separate coordinates track jump types even if products collide.

Use the ordinary series U(t)=Σ a_α t^α of those coefficients. Define the dilation D(t)_i=B_i t_i and Z(t)=Σ w_i t_i. At s=0,
```
U_0(Dt)=(1−Z(t))U_0(t),
U_0(t)=∏_(h≥1)(1−Z(D^(−h)t)).
```
At λ₀, Z(D^(-1)1)=1. Therefore U_0(D^h 1)=0 for all integers h≥0. In the Taylor expansion of r_j(s), every positive-order coefficient is a polynomial in j that vanishes at j=−1, so it is a combination of positive powers of j+1. On multi-index coefficients multiplication by (j_α+1)^r is exactly dilation of the whole series by D^r. At order m, the equation accordingly reads
```
U_m(Dt)=(1−Z(t))U_m(t)+sum of terms Z(D^r t) U_j(D^r t) with j<m, r≥1.
```
Evaluate first at t=D^(-1)1, then at t=1,D1,…, to prove U_m(D^h1)=0 by induction for all m,h. This proves cancellation at every order without a common numerical base.

## Quantitative remainder

Expand the coefficient recurrence into ordered words of jumps. If their partial log products are S_1,…,S_k and the final log product is S, the absolute coefficient before the r-factors is at most exp(−Σ S_i+O(S)), uniformly for bounded w_i. All increments lie in [log 2,log M]. Working backward from S gives Σ S_i≥S²/(2 log M)−O(S). The number of ordered jump words with S in a fixed unit interval is exp(O(S)), since their length is O(S). On a complex disk of radius c exp(−S) around a real s≥0, the product of the r-factors is uniformly bounded: the integral-ratio argument from the [single-jump remainder](https://github.com/eliottcassidy2000/math/blob/1efa124036afdc2e9999284607e8efdb537dabea/research/gilbreath-rare-doubling-flat-error-log-square-and-bulk-tilt.md) uses Σ exp(S_i)≤2 exp(S), true since each multiplier is at least two. The normalized m-th derivative of this word contribution is bounded by C^(m+1) exp(mS−S²/(2 log M)+O(S)). Sum by unit intervals in S and complete the square. The Taylor remainder is at most s^m exp[(log M)m²/2+O(m)]. Choosing m nearest log(1/s)/log M proves the stated bound at the nominal point.

The scalar rescaling of all w_i gives a simple first zero of the limiting product, only the first factor vanishing there. Locally uniform convergence of the denominator and its scalar derivative keeps that first root simple with derivative bounded away from zero. Hence the same bound applies to the rate shift. The finite-core first-return and tail-resolvent proof in the common-power note uses only one multiplier B among the allowed jumps and works unchanged here: large-height two-jump returns push the pole below 1/u, and return lengths B and 3B−1 remove periodic competitors.

The scale parameter in the remainder is the largest individual multiplier. This bound does not identify the sign or exact asymptotic of the correction, and the model is not Collatz or the prime wall.
