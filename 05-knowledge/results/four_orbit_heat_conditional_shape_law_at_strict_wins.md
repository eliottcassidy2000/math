# Four-orbit parity wins have a conditional shape law

[Gauss's four-orbit frequency theorem](https://github.com/eliottcassidy2000/math/blob/03b25b5b64af1d4d377b48877d5ded1b7166c477/05-knowledge/results/four_orbit_gaussian_heat_minimum_and_repunit_shapes_20261212.md#when-the-coupled-rail-wins-and-how-often) shows a strict coupled win exactly when the two character gaps u,v agree and are positive. Here is what the optimal shape looks like *inside* those rare tied-gap cutoffs, rather than along one deterministic repunit rail.

Fix a qualifying prime p and write h=(p−1)/4. Let cutoffs N=R−1 be uniform on 0,…,p^L−1. Conditional on u=v>0, let Q=p^e₂ and C be the optimal normalized folded imbalance. Then as L→∞
```
C/Q  ⇒  (1+|cos Θ|+|sin Θ|)/2,  Θ uniform modulo π/2.
(u−L/4)/sqrt(L)  ⇒  Normal(0,(p+1)/(16(p−1))).
```
These two limits are independent. The price CDF on [1,(1+√2)/2] is
```
F(x) = 1 − (4/π) arccos((2x−1)/√2),
```
and the mean price in units of Q tends to 1/2+2/π. This uses the folded imbalance, not total visible mass.

## Conditioning on a lattice return does not freeze the Gaussian angle

Let A and B be Gauss's bands [h,2h−1], [2h,3h−1] in the residue chain. After the L digits, put S=u−v and T=u+v. The transition is P=(1−1/p)U+I/p, U uniform averaging. It is strictly positive on all states. Up to a unit the Gaussian generator is p^e₃ π^(u+v), where π is a Gaussian prime of norm p. On S=0 its angle is 2uψ, ψ=arg π. The angle ψ/π_circle is irrational: otherwise π/π̄ is a root of unity, contradicting the distinct prime ideals above p.

Condition on S=0 by the Fourier integral in its integer frequency x. For a nonzero angular Fourier mode m modulo π/2 use α=8mψ. On the strict-return event, testing the angle is exactly the factor exp(iαu). Its numerator together with a centered Gaussian test of T is the integral of the length-L matrix power associated to
```
P · diag exp(i x (1_A−1_B) + i α 1_A + i t (1_A+1_B)/sqrt(L)).
```
For t=0, the tilted matrix can have spectral radius 1 only if the phases on all three categories are equal: equality in the triangle inequality at a maximal eigenvector coordinate, and positivity of P, force equality on every entry; the eigenvector equation then makes the common rotated direction constant. The zero category has phase 1, so equality would force −x=0 and x+α=0 modulo 2π. Impossible. The spectral radius thus stays uniformly below 1 on compact x∈[−π,π], also with the small t/sqrt(L) perturbation for fixed t. The resulting powers are exponentially small uniformly in x (use a fixed resolvent circle enclosing the spectra). Multiplying by the centering scalar changes no magnitude. Since P(S=0) is of order L^(−1/2), every nonconstant conditional angular Fourier coefficient tends to zero, including when combined with the Gaussian test.

For m=0, use the same local-limit integral as in Gauss's proof, now with the second variable t/sqrt(L). At stationarity S-increment 1_A−1_B has mean zero and variance 1/2; T-increment 1_A+1_B has mean 1/2 and variance 1/4. Their centered cross covariance is zero at each lag. Each lag-k covariance is p^(−k) times the lag-zero covariance because P acts on mean-zero functions by p^(−1). Thus the two diagonal asymptotic variances are σ_S²=(p+1)/(2(p−1)), σ_T²=(p+1)/(4(p−1)). The logarithm of the simple leading eigenvalue near (x,y)=(0,0) is i y/2−(σ_S² x²+σ_T² y²)/2+O((|x|+|y|)^3); its analytic projection tends to the uniform one. As usual, integrate x on the scale 1/sqrt(L), and use the uniform gap on its complement away from zero. Dividing by the identical local-limit integral at t=0 yields exp(−σ_T² t²/2) for the conditional law of (T−L/2)/sqrt(L). The path event u=v=0 is exponentially small, so removing it changes none of these limits. Since u=T/2 on the return event, the claimed variance follows.

Angular Fourier modes and the scalar characteristic tests together give product convergence. Finally on a strict win |g|=Q and the cost is (Q+|Re g|+|Im g|)/2, giving the law and mean stated above. The conditioning is essential: equidistribution of a single deterministic sequence of powers would not by itself establish the distribution of powers chosen by the digit count.

## Equal-gap frequency for any fixed number of orbit characters

The same calculation also gives a higher-rank digit census without asserting that tied gaps select the shortest imbalance when there are more than four orbits. Let the signed orbit count be m≥4, h=(p−1)/m, and let u_j=e_j−e_(j+1), j=1,…,m−2 be all successive gaps among the m−1 nonconstant characters in their natural order. For uniform N in [0,p^L), the probability that all u_j are equal and positive is asymptotic to
```
1/sqrt(m−2) · [ m(p−1)/(2π(p+1)L) ]^((m−3)/2).
```
Indeed u_j counts visits to the j-th band [jh,(j+1)h−1] of stationary mass 1/m. Put r=m−3 and track (u_1−u_(m−2),…,u_r−u_(m−2)). The one-step centered covariance is (I_r+J_r)/m, with J_r the all-ones matrix, and lag-k covariance is p^(−k) times this. The determinant of the asymptotic covariance is (r+1)[(p+1)/(m(p−1))]^r. The possible increments include 0 and each coordinate unit, so the same positivity argument for the tilted transition matrix excludes all nonzero torus resonances. Fourier integration on the r-dimensional torus gives the displayed value. The all-zero equal pattern is exponentially small as before. At m=4 this reduces exactly to Gauss's strict-win count; for larger m it is only an exact equal-gap frequency, not a phase-minimum assertion.
