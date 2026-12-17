# The Pascal minimum changes regimes at a square-root boundary

Let X_n denote the [unrestricted exact minimum](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md), and let X_n^(R) denote the minimum with order capped at R. Define a nonnegative weight w_R(k)=X_(R+k)^(R)/X_(R+k) for k≥0. The ratio compares the fixed-order exponential tail with the unrestricted factorial prefix. It has a sharp square-root crossover:
```
w_R(floor(t sqrt(R))) → exp(−t²/2)  for t≥0.
sum_(k≥0) w_R(k) = sqrt(π R/2) + 1/e + 4/3 + o(1).
```
In particular after normalization the weights on `k/sqrt(R)` converge to a half-normal law. This is an exact consequence of the preselection minimum, not a distribution of primes or a prime-gap claim.

## Uniform formula and scale transition

Put α=1/e. The [factorial law](https://github.com/eliottcassidy2000/math/blob/227392bd76be72f8cbd9f45758d6d1ea487d322a/research/gilbreath-positive-pascal-bank-euler-factorial-asymptotic.md) and [generating-function amplitude](https://github.com/eliottcassidy2000/math/blob/200ee5c0a947f821d2424d843ebe74997adf487d/research/gilbreath-positive-pascal-unrestricted-factorial-asymptotic.md) give `X_n=C n! n^(−1−α)(1+O(1/n))` and `X_(R+1)/X_R=R−α+O(1/R)`. At the cap the affine intercept is B_R=X_(R+1)−R X_R. The exact capped continuation is
```
X_(R+k)^(R) = R^k [X_R+B_R/(R−1)] − B_R/(R−1).
```
As B_R/X_R=−α+O(1/R), the resulting uniform formula is
```
w_R(k) = (1+O(1/R)) · [product_(j=1)^k (1+j/R)^(-1)] · (1+k/R)^(1+α).
```
The error is uniform over all k≥0, including k=0. If k=o(sqrt R) the ratio tends to 1; in the square-root window it has the stated Gaussian profile; if k/sqrt R→∞ it tends to zero. At the larger scale k/R→λ>0, its logarithm divided by R tends to `λ−(1+λ)log(1+λ)`. These are Riemann sums of the same exact logarithmic product, not separate model assumptions.

## First correction and the integrated law

Write t=k/sqrt R, retaining the exact grid point rather than rounding t in a correction term. Uniformly for 0≤t≤sqrt(20 log R), expansion of the logarithmic product gives
```
log w_R(k) = −t²/2 + [(α+1/2)t + t³/6]/sqrt R + O((1+t⁴)/R).
```
Indeed the linear term of log(1+j/R) sums to k(k+1)/(2R), the quadratic term uses k(k+1)(2k+1)/6, and the factor (1+k/R)^(1+α) contributes the other linear correction. After exponentiation the integrated remainder is O(R^−1/2), using the Gaussian times O((1+t⁶)/R). For k≤R, log(1+j/R)≥j/(2R) supplies a uniform e^(−t²/4) bound times a fixed constant. At k≥R the first R factors already cost exponentially and every further factor costs at least 1/2, dominating the polynomial. Thus the omitted tail gives o(1) even for the first correction.

The Gaussian trapezoid sum on the half-line is sqrt(πR/2)+1/2+O(R^−1/2). The correction Riemann sum tends to
```
integral_0^∞ e^(−t²/2)[(α+1/2)t+t³/6] dt = α+5/6.
```
Together they give the stated constant α+4/3. The same tail bound proves convergence against every bounded continuous test function.

The crossover retains the same marked cap on both sides of the comparison, as in the [first-hit carry rule](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), but prices the two distinct recursions before taking their ratio. The [fold's exact signed boundary](https://github.com/eliottcassidy2000/math/blob/a861ee8ff1229025b9b3b0974c8d0acf3f969051/research/gilbreath-arbitrary-depth-compact-repair-plotkin-law.md) and the [endpoint budget with local tilt](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) are separate examples of why the first boundary term survives an integrated profile. Here the crossover and its constant are unconditional within the positive-offset preselection model.
