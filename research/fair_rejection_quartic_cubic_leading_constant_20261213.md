# The leading constant at a quartic-modulus, cubic-phase rejection threshold

Extend the [critical prefactor result](https://github.com/eliottcassidy2000/math/commit/72521fcef9bcbee15f4704de8e086957596cf3ed). Let P be a real coefficient polynomial with M=P(1)>0 and with a unique unit-circle maximum of |P| at 1. Suppose its normalized local logarithm is
```
log(P(e^(it))/M) = i μ t + i β t³ − γ t⁴ + O(t⁵),
β ≠ 0, γ > 0.
```
Then the exact asymptotic coefficient norm is
```
||P^m||_(coeff,1) ~ M^m m^(1/8) · sqrt(3|β|) Γ(3/8)/(π^(3/2) γ^(3/8)).
```
For a fair three-site AND tile, P=(1+3z+3z²−z³)/8; M=3/4, |β|=1/6 and γ=1/12, so the constant is Γ(3/8)·12^(3/8)/(sqrt(2)π^(3/2)). Here the l¹ coefficient norm is the minimum offline fair-rejection probability; no reveal deadline is imposed.

**Proof.** Normalize by M^m and write the coefficients c_j. Set y=(j−mμ)/sqrt(m), L=m^(1/4), and use t=x/L in coefficient inversion. On compact x-intervals the amplitude tends in smooth norm to exp(−γx⁴), and the oscillatory phase is L(βx³−yx)+O(1/L) on compacts, with its derivatives. In particular coefficient inversion is m^(-1/4) times 1/(2π) times this oscillatory integral. The O(1/L) follows from the odd imaginary expansion through order three. This localization is uniform for bounded y: away from small |t| the contribution decays exponentially, and outside a sufficiently large fixed |x| cutoff the phase derivative divided by L is bounded below in magnitude by c x². Integration by parts gives O(L^(-1)) from these tails, using amplitude bounds O(exp(−c x⁴)) and derivative O(|x|³ exp(−c x⁴)). For a bounded x cutoff use ordinary nondegenerate stationary phase (quadratic Taylor expansion at each stationary point and the Fresnel integral).

For y in a compact interval with the sign of β and bounded away from 0, let s=sqrt(y/(3β)). The two stationary points ±s give conjugate contributions, with second derivative of magnitude 6|β|s. Uniformly on this interval,
```
c_j = m^(−3/8) sqrt(2/π) exp(−γs⁴)/sqrt(6|β|s)
      · cos(2βs³ m^(1/4) − sgn(β)π/4) + o(m^(−3/8)).
```
(The cosine is unchanged by simultaneous reversal of the two displayed phase signs.) On a compact interval of opposite-sign y the phase has no stationary point and c_j=o(m^(-3/8)) uniformly.

Summing absolute values on a fixed good compact interval, the y mesh is m^(-1/2). The Riemann approximation error, after scaling out m^(1/8), tends to zero because the bounded-interval integrand is Lipschitz with constant O(m^(1/4)). The cosine's phase is strictly monotone there with derivative bounded away from zero after dividing by m^(1/4). Change to its phase coordinate and average |cos| over short periods to get mean 2/π against the smooth envelope. This averaging is why the two conjugate contributions must not be counted as independent absolute values.

To extend the interval to the full line, Parseval and the quartic peak give sum |c_j|²=O(m^(-1/4)). Applying Parseval to the centered derivative gives sum (j−mμ)²|c_j|²=O(m^(3/4)): at scale t the derivative is O(m t²) times the normalized modulus, and the remainder away from zero is exponentially small. Cauchy–Schwarz bounds the omitted |y|<ε contribution by O(sqrt(ε) m^(1/8)); on |y|>T the same inequality with the squared centered offsets bounds it by O(T^(-1/2) m^(1/8)). Now take ε down to zero and T to infinity. Substituting |y|=3|β|s² in the limiting envelope gives
```
(2/π) sqrt(2/π) sqrt(6|β|) ∫_0^∞ s^(1/2) exp(−γ s⁴) ds,
```
which equals the stated constant. Thus the absolute coefficient mass is set by a macroscopic frequency interval of width sqrt(m), even though the modulus concentrates on angles of order m^(-1/4).
