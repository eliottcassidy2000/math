# The partial wheel register interpolates between a wrapped Gaussian and a Poisson cloud

**Independent Granville retention only.** Use x_n and sigma_n from the [critical unmarked profile](https://github.com/eliottcassidy2000/math/commit/8076e01db0e6f9079d3c96da69d887fdad600c65). Write W_n for its odd wheel, choose any divisor R_n|W_n to keep as an additional mark, and let V_n=W_n/R_n be the forgotten wheel. Write P_n' = phi(V_n)/V_n. Compare the joint law of (G_n mod M_n, G_n mod R_n) to independent uniforms on the odd classes mod M_n and the unit classes mod R_n. Here M_n is a power of two. At
```
       M_n R_n/(P_n' sigma_n) -> lambda in (0,infinity)
```
there are two possibilities.

* If P_n'→0, the exact same Poisson–Gaussian TV curve F(lambda) holds as in the unmarked problem. In particular retaining R_n shifts the mixing scale down by precisely phi(R_n): the new scale P_n' sigma_n/R_n equals P_n sigma_n/phi(R_n), where P_n is the density among odds for the whole wheel.
* If P_n'→p_* >0, pass to any subsequence on which, for each odd prime, membership in V_n converges. Let V_infty be the set of eventually included primes at each fixed position. Put P_infty=prod_(p in V_infty)(1−1/p), so P_infty≥p_*, and theta=p_*/P_infty. To generate the limiting likelihood:
  1. Choose a uniform phase U in [0,1), and independently a uniform pro-residue u_p modulo each p in V_infty.
  2. Retain each h in Z whose residues u_p+h are nonzero for every such p, and independently thin those sites with probability theta. Write E_h for the resulting indicator.
  3. The limiting likelihood is
```
               Z = lambda sum_(h in Z) E_h phi(lambda p_* (h+U)).
```
The TV limit is (1/2)E|Z−1|. At R_n=W_n, all E_h=1 and this is the wrapped Gaussian. Leaving a fixed subwheel unmarked gives the wrapped weights with that subwheel's exact CRT mask, rather than an interpolation chosen only from the density.

The second case allows prime membership to escape to infinity: even if V_infty is empty, P_n' may approach a value less than one and produce genuine iid thinning of the lattice. Conversely two forgotten wheels of the same limiting density need not supply the same finite-pattern correlations. This sharpens the marked/unmarked distinction in [Hadamard's cutoff](https://github.com/eliottcassidy2000/math/commit/984a1c9a2717b264c0d12c6106c87051b0cc8965), [Euler's critical-law calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/e4b0b6fdaab6d74c745ddc2bfffb7b64bb6fad95), and [Gauss's contrast](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c). It concerns the endpoint, not a folded higher digit or actual primes.

## Proof: identify the true lattice spacing before averaging

Sample the two reference registers uniformly. For a fixed unit class r mod R=R_n, their CRT representative b mod MR runs through r+R j, with the parity of j fixed (up to the choice of representative r). The eligible lifts are b+MR h, where the unmarked criterion is gcd(u+h,V)=1 with u=(MR)^(-1)b mod V, after an irrelevant shift of h to center around x_n. Since 2R is a unit mod V, breaking j into complete periods modulo 2V shows that the normalized spatial phase is asymptotically uniform and independent of the uniform CRT phase u mod V. More explicitly each complete period visits all phases mod V once, and changes b/(MR) by at most 2V/M. The remaining short period carries O(V/M) of the mass. Here V≤W_n=x_n^{o(1)} and the assumed scale gives M=x_n^(1/2−o(1)), so the errors vanish uniformly in r. Centering at x_n only rotates the spatial phase; the corresponding phase-dependent translate of h preserves uniform u and its independence. This is a quantitative reason to leave the marks attached until after the comparison.

The Gaussian envelope and dyadic-boundary error in the linked proof are unchanged, even when the residue statistic remembers R: taking a pushforward cannot increase the L1 error. On these fibers the spacing is MR/sigma_n. The reference mass per pair is 2/(M phi(R)), so each eligible site contributes, after normalizing,
```
       [M phi(R)/(P_n sigma_n)] phi(t)
          = [MR/(P_n' sigma_n)] phi(t).
```
All error statements can be averaged under the reference measure; sites outside the reference support at an adjacent block have o(1) total mass by the frozen-wheel comparison.

If P_n'→0, the spacing goes to zero and the factorial-moment proof for the unmarked cloud applies with the product restricted to the primes of V_n. The truncated Euler product still averages exactly one and the uniform collision-tail bound only improves when primes are omitted. Thus eligible sites in scaled windows converge to a Poisson process of rate 1/lambda.

If P_n'→p_*>0, the spacing instead has positive limit lambda p_*. For a finite set of distinct integer offsets h_1,...,h_ell, first separate primes q≤B from q>B. For B greater than the offset span every large prime forbids ell distinct residues, so their factor is
```
          prod_(q|V_n,q>B)(1−1/q)^ell  times [1+O_ell(1/B)].
```
At fixed B the small-prime factor converges by the membership hypothesis. Send B to infinity; the residual factor becomes theta^ell. Inclusion–exclusion then determines the whole finite eligibility law, yielding the independent thinning description. Together with the independent spatial phase this gives convergence of compact weighted sums. In both cases the omitted average tail is bounded by the Gaussian tail in the limit, and the resulting limiting likelihood has mean one. In the lattice case this last check integrates the uniform U, giving lambda p_* times the integral of phi divided by the lattice spacing lambda p_*. Apply the bounded continuous test min(1,Z) as in the unmarked case.

## Ordering the lattice curves and distinguishing real thinning

All these lattice TV curves are strictly increasing from zero to one. The random measure N=sum_h E_h delta_(h+U) is stationary and ergodic under real translations. The CRT rotation by one is ergodic because it is transitive on every finite prime projection; adding independent Bernoulli sites preserves ergodicity (the Bernoulli shift is mixing), and the uniform suspension phase makes the process stationary for real shifts. Its intensity is p_*. At a random origin the likelihood is the Gaussian smoothing of N divided by p_*, of bandwidth 1/(lambda p_*). A smaller lambda means convolving the larger-lambda likelihood field once more with a Gaussian. Stationarity and Jensen order every convex loss. For strictness of TV, the random smoothed field cannot be identically 1: if it were constant at the origin almost surely, stationarity, continuity and rational shifts would make the whole field constant, and injectivity of Gaussian smoothing on tempered measures would make the original atomic measure Lebesgue. Its mean is 1, so with positive probability it is on each side of 1. Ergodicity puts both signs on almost every typical orbit; a further Gaussian convolution takes positive weight from both, giving strict Jensen for absolute loss. The wider Gaussian averages tend to the intensity by the ergodic theorem (truncate rescaled tails in L1); the narrow Gaussian tends to zero almost surely at a uniformly shifted origin, since the distance to the nearest lattice site is positive almost surely. This gives the endpoints for TV.

**Fixed finite forgotten CRT core.** Let W_* be the fixed squarefree product of that core, with no escaped factor (theta=1). The likelihood is a wrapped Gaussian on the circle of length W_* with Fourier multiplier c_(W_*)(k)/phi(W_*), the normalized Ramanujan sum. In the highly mixed limit lambda→0 only frequencies ±1 matter, because |c_(W_*)(1)|=1 and subsequent frequencies have Gaussian suppression. Integrate the resulting signed cosine to obtain
```
F(lambda) ~ [2/(pi phi(W_*))] exp[-2 pi²/(lambda² phi(W_*)²)].
```
When the core is still finite but 0<theta<1, the Bernoulli-thinned Gaussian sum has a different asymptotic. Given the phase and periodic CRT mask, its mean's deviation from 1 is exponentially small by that same finite-core Fourier calculation. Its variance is asymptotic to lambda(1−theta) integral(phi²) by Riemann sums; the independent summands satisfy the Lindeberg bound since their individual maxima are O(lambda). Normal convergence with bounded second moments gives
```
F(lambda) ~ sqrt(lambda (1−theta))/(2 pi^(3/4)).
```
Thus a lost population of large wheel primes can change exponential smoothing into a square-root profile without altering a single fixed prime in the limiting core. At the opposite end, for any positive-density lattice case, let phi(t)=1/lambda. For large lambda at most one site lies in [−t,t]; the chance one is retained is exactly 2t/lambda by intensity and random phase. The expected weighted mass outside is O(1/(lambda t)). Hence 1−F(lambda)~2 sqrt(2 log lambda)/lambda, the same leading overlap as the unmarked Poisson case.

**Same density, different limit.** As a concrete pair let p_*=2/3. Forgetting only prime 3 gives the deterministic CRT hole every third position with theta=1. Forgetting instead just the primes between A_n^(2/3) and A_n gives the same limiting density by Mertens, but no fixed prime survives in the forgotten core, with theta=2/3. Thus the first curve decays exponentially in 1/lambda² and the second like a constant times sqrt(lambda). Even their exact marked mixing scales agree: the difference is which residue interactions survive, not how many sites survive in the mean.

The [nearest-site sparse expansion](https://github.com/eliottcassidy2000/abstract-structures/commit/b61f3df159cd52445bc043b40f2b3c2bdc5157c3) actually holds without independent lattice eligibility. With a=lambda p_* and phi(r)=1/lambda, when a≥2r retain only the absolute nearest lattice site. Its location is uniform in [−a/2,a/2] and its eligibility has marginal p_* independently of that location. Its contribution to expected overlap is exactly 2r/lambda+2 PhiBar(r)−2 PhiBar(a/2); all other sites have total expected weight 2 PhiBar(a/2). Since overlap is increasing and 1-Lipschitz in weight, the error from 2r/lambda+2 PhiBar(r) lies in [−2 PhiBar(a/2),0] without any condition on the correlations of the CRT mask. This resolves the next sparse term for every positive-density partial profile.
