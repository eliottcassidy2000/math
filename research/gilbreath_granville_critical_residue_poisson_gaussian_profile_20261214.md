# The critical residue window in the Granville model is Poisson–Gaussian

**Exact limit in the growing-wheel random model, not an actual-prime statement.** Let G_n be the n-th retained integer in the dyadic specification of [Perez Ibarra and Flores Rodriguez, §§1.3, 9.1](https://arxiv.org/html/2612.17568v1). Let x_n be the deterministic inverse-mean location (the first x at which the expected count is at least n), let sigma_n=sqrt(n) log x_n, and let P_n=prod_(3≤p≤A_n)(1−1/p) be the density within the odd integers of the wheel of the block containing x_n. For powers of two M_n with
```
                 M_n/(P_n sigma_n) -> lambda in (0,infinity),
```
the total variation distance from G_n mod M_n to the uniform odd residue law converges to
```
 F(lambda) = (1/2) E| Z_lambda - 1 |,
 Z_lambda = lambda sum_{t in Pi_{1/lambda}} phi(t),
 phi(t) = exp(-t²/2)/sqrt(2 pi).
```
Here Pi_{1/lambda} is a homogeneous Poisson point process on the real line, of intensity 1/lambda. Equivalently the likelihood ratio at a uniformly sampled odd residue converges in distribution to Z_lambda. The critical scale is P_n sigma_n ~ 2 exp(-gamma) sqrt(n) log n / log log n. Considering subsequences avoids any artificial choice of rounding the powers of two.

The result supplies the fixed-ratio window left by [Hadamard's two extreme regimes](https://github.com/eliottcassidy2000/math/commit/984a1c9a2717b264c0d12c6106c87051b0cc8965) and [Euler's residue-cutoff derivation](https://github.com/eliottcassidy2000/abstract-structures/commit/3ab1a72dfc535563e7f5cb378557a229f0c41d56). It complements [Shannon's widely spaced sampled-apex coupling](https://github.com/eliottcassidy2000/math/commit/de029fc3e6a1e01890cebe597a4ed5ffd73e398c): the limit here is an unmarked single endpoint at critical precision, not a conclusion about its higher folded bits or about several nearby ranks.

## 1. The integer endpoint is a Gaussian envelope on eligible sites

Write rho_n=P_n/2 for density among all integers, and set t_x=(x−x_n)/sigma_n. The block formulas give x_n~n log n. In any fixed central range |t_x|≤T, the expected count before x is n+sqrt(n)(t_x+o_T(1)); its variance is n(1+o_T(1)). Indeed a full wheel period contributes its length divided by the local log, and the partial-period error in the mean is O(Q/log x_n). The elementary primorial bound and the cutoff A(x)=log x exp(−sqrt(log log x)) give Q=x_n^{o(1)}, hence negligible error compared to sqrt(n). The slow logarithm gives the linear mean slope over this central range, including across a dyadic endpoint by splitting the interval. Variance follows from sum(q_j²)=o(n) since the Bernoulli keep probabilities tend to zero. Here the small inverse-mean overshoot is at most one.

For independent Bernoulli sums the local CLT in this regime follows directly by Fourier inversion: the centered characteristic function is exp(−V u²/2+O(V|u|³)) for small u, and its modulus is at most exp(−2V sin²(u/2)) on [−pi,pi]. Scale u by 1/sqrt(V), then use dominated convergence in the Fourier integral; the absolute error o(1/sqrt(V)) is uniform in the target integer because its Fourier phase has modulus one. These bounds are uniform in the central range above. Multiply the probability of count n−1 before x by the keep probability at x to get, on eligible sites,
```
                 P(G_n=x) = [phi(t_x)+o_T(1)]/(rho_n sigma_n).
```
The tail beyond |t_x|>T has limsup O(1/T²), from the count variances and the two mean displacements. Crossing a dyadic boundary changes the growing cutoff by less than one and introduces at most one prime q tending to infinity. On the fixed central range, replacing both eligibility sets by the wheel at x_n alters at most O_T(rho_n sigma_n/q)+x_n^{o(1)} sites: count by complete periods of the combined wheel and one remainder. The corresponding change in the central probability mass in L1 is o_T(1), including the change in normalizing density. Hence one frozen wheel is sufficient for this limit. This freezes only the local comparison, not the random underlying selection law.

## 2. A random unmarked residue sees a Poisson cloud of eligible sites

Write W for the odd part of the frozen wheel. Sample an odd residue a uniformly modulo M=M_n; write integers in that fiber as x=a+M(b_0+h) with b_0=floor(x_n/M). Since both 2 and M are units mod W, the eligibility condition becomes
```
              gcd(U+h,W)=1,
 U=M^(-1)(a+M b_0) mod W,
```
and U differs in TV from uniform mod W by O(W/M)=o(1). (This compares the deterministic fibers under uniform a; it does not replace the retention model.) The rescaled positions t_x differ from h M/sigma_n by at most M/sigma_n=o(1). Set H=sigma_n/M, so H→infinity and P_n H→1/lambda.

For disjoint bounded intervals of rescaled positions, the counts of these surviving h converge jointly to independent Poisson counts, of means interval length divided by lambda. Here is a self-contained factorial-moment proof. For ell distinct offsets h_i in a bounded multiple of H, the joint unit probability is P_n^ell times the singular product
```
              prod_(3≤p≤A_n) (1−nu_p/p)/(1−1/p)^ell,
```
where nu_p is the number of distinct h_i mod p. Truncate at y=(log H)/(4 log 4), so the odd primorial W_y is at most H^(1/4), and y<A_n eventually. The tail ratio above y is 1+o(1), uniformly in distinct tuples. For noncollision primes the log contribution is O_ell(1/p²). Collision primes >y divide the product of differences. For any one nonzero difference of size O(H), there are at most O(log H/log y) such prime divisors, so their total reciprocal is O(log H/(y log y))=o(1); use the finite number of pairs.

On the truncated product, independently averaging each h_i over its assigned integer interval, of length comparable to H, makes its residues mod W_y uniform with multiplicative error 1+O(W_y/H). For independent uniform residues the product has expectation **exactly one**: at a prime p sample also the auxiliary U, and conditional on it the shifts U+h_i are independently uniform, giving numerator expectation (1−1/p)^ell. CRT multiplies these identities. Excluding coincident offsets changes the truncated average by o(1): there are O(H^(ell−1)) coincidences and the truncated product is at most O_ell((log y)^ell). This gives every mixed factorial moment of independent Poisson variables. The Poisson law is moment-determinate (it has an everywhere finite moment-generating function); tightness and factorial moment convergence on each bounded union give the claimed process limit. The o(1) displacement of the lattice origin is harmless: deterministic intervals of shrinking width have expected count o(1). This proof uses joint offsets and not a variance approximation to the one-point wheel count.

## 3. Transfer the cloud to total variation

At a uniformly sampled odd residue a, the likelihood ratio of the endpoint law is (M/2) sum of the probabilities of the sites in its fiber. On |t_x|≤T, the Gaussian approximation in Section 1 and the frozen wheel reduce this ratio, with vanishing mean error, to
```
             [M/(P_n sigma_n)] sum_{eligible t_x in [-T,T]} phi(t_x).
```
To justify the mean error, average over a: each unnormalized absolute error at an integer site is counted once after multiplying by M/2. The point-process limit transfers the compact sum to lambda times the same sum over Pi. The original discarded tail has mean O(1/T²) under uniform a, while the Poisson discarded tail has mean integral_(|t|>T) phi(t) dt. Let T→infinity to obtain weak convergence of the full likelihood ratio. Both the original likelihood and the stated limit have mean one. Total variation equals 1−E min(1,likelihood), so weak convergence already gives the claimed TV limit by a bounded continuous test.

## Shape of the transition

The curve is continuous and strictly increasing from zero to one. Continuity follows from Poisson coupling on compact intervals and uniform expected tail control. For lambda_2>lambda_1, obtain the lower-intensity process by thinning the higher-intensity process, so the conditional mean of Z_(lambda_2) is Z_(lambda_1). Jensen gives monotonicity. It is strict: with positive probability the parent process has sufficiently many points in a fixed central interval and its outer weighted sum is below 1/lambda_2. Given that event the thinning can preserve all these points or omit them all, putting positive mass on either side of 1. For the required outer-tail event, take a wider empty annulus and use Markov on the farther integrable tail.

As lambda→0, the centered Poisson integral divided by sqrt(lambda) tends to a normal with variance integral(phi²)=1/(2sqrt(pi)), by expanding its Poisson characteristic exponent; uniformly bounded second moments give convergence of first absolute moments. Thus F(lambda) ~ sqrt(lambda)/(2 pi^(3/4)). As lambda→infinity, put t_lambda=sqrt(2 log(lambda/sqrt(2 pi))). A point in [−t_lambda,t_lambda] already makes Z≥1; the probability of this event is 1−exp(−2t_lambda/lambda). The expected total weight outside is O(1/(lambda t_lambda)) by the Gaussian tail estimate. Thus 1−F(lambda)~2sqrt(2 log lambda)/lambda. The Gaussian alone is the spatial law; the unmarked residue transition is the Gaussian-weighted Poisson law.
