# A fixed failure count changes the half-guard Gaussian variance

On synthetic pass/fail words, let C_n be the optimized half-unit guard cost, and F_n the number of failures. For a uniformly shuffled word with exactly floor(n/2) failures,
```
(C_n − 8n/11)/sqrt(n)  →  Normal(0, 2394/14641).
```
The variance per step converges to the same constant. It is strictly smaller than the fair independent variance 378/1331. This extends the [stationary mean and independent Gaussian result](https://github.com/eliottcassidy2000/math/blob/05c16a3b3307c150bdf8362aad723c8b107de572/research/gilbreath-half-guard-typical-ordered-pattern-cost.md) rather than treating the local mean as a statement about fixed-count fluctuations. Nothing is assumed about the actual prime failure pattern.

## Joint fluctuation matrix

Use the [five-state reverse transition table](https://github.com/eliottcassidy2000/math/blob/77eb2a25e4373b239c24290c3c6231e1f005e476/research/gilbreath-half-guard-optimal-cost-spectrum-by-counts.md), with rows indexed A,B,C,D,E and independent fair pass/fail bits. The stationary masses are (2,4,1,2,2)/11 and the mean reward is 8/11. The Poisson correction h=(0,2,−8,−15,−3)/11 solves h−Ph=E[cost increment | state]−8/11. Thus r−8/11+h(next)−h(state) is a martingale difference, with numerators over 11
```
state     pass     fail
A          −6        6
B          −8        8
C           0        0
D           4       −4
E          −3        3
```
The second martingale increment is the failure bit minus 1/2. Averaging products gives the exact covariance-rate matrix
```
[378/1331    21/121]
[  21/121      1/4 ]
```
and the boundary correction h(final)−h(initial) is bounded. This already gives the joint independent-model Gaussian law. In particular cost and count have nonzero covariance despite the same limiting mean after conditioning.

## Conditioning at an exact count

Here are the details allowing exact-count conditioning, which does not follow solely from a joint distributional CLT. Let P(s,θ) be the transition matrix with each pass/fail edge weighted by exp(s(r−8/11)+iθ(bit−1/2))/2. Near (0,0) its simple leading eigenvalue is analytic, and the quadratic expansion of its log is determined by the covariance matrix above (differentiate the spectral moment-generating function at zero, or sum the martingale covariations). The other eigenvalues are uniformly strictly inside the unit circle there.

For θ away from 0 in [−π,π], P(0,θ) has spectral radius strictly below one. Indeed an eigenvalue of modulus one forces equality of the phases on every outgoing edge, by the equality case of the triangle inequality and irreducibility. The self-loops at B (pass) and E (failure) would then force the same eigenvalue to equal both exp(−iθ/2) and exp(iθ/2), impossible away from zero. Compactness supplies a uniform gap away from zero, also for s=O(n^(−1/2)).

Extract the coefficient F_n=floor(n/2) by Fourier integration in θ. With s=z/sqrt(n) for fixed real z, rescale θ=y/sqrt(n). On bounded y the integrand tends to a Gaussian with exponent (Σ_CC z²+2iΣ_CF zy−Σ_FF y²)/2; the floor in F_n changes its phase by o(1). Outside that bounded range, the local eigenvalue bound exp(O(z²)−c y²) gives domination, and the outer spectral gap makes its contribution exponentially small. The initial-state and terminal-vector factors tend to 1. Divide by the integral at z=0. Evaluating the Gaussian integral gives the limiting moment-generating function with variance Σ_CC−Σ_CF²/Σ_FF = 2394/14641. The same local bound applies for bounded complex z, yielding moment convergence by analytic differentiation. Conditioning on exactly half failures is exactly uniform shuffling, so this proves the stated limit.

**Interpretation:** fixing the total number of failures removes the fluctuation that is predictable from the count, but not the fluctuation in their ordering. This is the stochastic counterpart of the finite [ordering spectrum](https://github.com/eliottcassidy2000/math/blob/77eb2a25e4373b239c24290c3c6231e1f005e476/research/gilbreath-half-guard-optimal-cost-spectrum-by-counts.md).
