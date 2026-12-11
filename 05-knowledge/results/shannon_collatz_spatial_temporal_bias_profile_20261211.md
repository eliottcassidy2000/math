# A spatially and temporally inhomogeneous carry-clock profile

Fix coprime A>B>=1, A>=10, r=B/A<=1/10. In tour t at position i independently choose the long return with probability p_(i,t) in [1/4,3/4]. The array may be arbitrary and change with n. In normalized coordinates the clock is Q=A^n-B^n, with positions of weights u^i where u=A/B mod Q. Let a_j be the j-th single-unit-carry frequency, let m_j be the complex mean of its character after all tours, and put w_j=|m_j|^2. If sum_j w_j -> lambda in (0,infinity), then total variation from uniform tends to
~~~
 2 Phi(sqrt(lambda/2))-1.
~~~
The winning scalar is the *weighted* sum of phase-corrected pulse cosines, with weights |m_j|. This differs from [Hadamard's extension to a common bias that can tend to zero](https://github.com/eliottcassidy2000/math/commit/c94a5d3ffa57d3b10193ea793c79e4098d005b37): here the biases need not agree at any pair of positions or times, but stay in a fixed moderate range.

## Decay bookkeeping

Write V_i=sum_t p_(i,t)(1-p_(i,t)). These weights vary by at most a factor 4/3. Fourier energy at centered phase theta is the sum over sites and tours of phi_p(theta_i), where phi_p(x)=-(1/2)log(1-4p(1-p)sin^2(pi x)). A unit at j has geometric pulse theta_i=r^d/[A(1-r^n)], where d is the cyclic distance along its tail. Write E_j=-(1/2)log w_j for its full energy.

For large n each pulse energy is at most 21.2 V_j/A^2: use sin^2 x<=x^2 and -log(1-y)/y<=1+y/[2(1-y)]<=1.055 for y up to sin^2(pi/[A(1-r^n)]), then use V_i/V_j<=4/3 along the tail. Comparing energies of any two translated pulses pointwise also gives E_min/E_max>0.71 for large n, since the ratio of the smallest and largest phi at any pulse amplitude is at least (3/4)/1.055. Consequently max w_j=O(n^(-0.71)) in the stated window, and the number of tours is Theta(log n) with constants depending on A,B.

For multi-site clusters use Hadamard's clipping argument in the weighted 2-norm. Put y_i=min(|theta_i|,1/4). Then phi_p(theta_i)>=16p(1-p)y_i^2. A nonzero integer carry satisfies 1<=A y_i+B y_(i+1), so a cluster on sites C costs at least
~~~
 16 sum_(i in C) V_i / (A+B sqrt(4/3))^2
   >= 0.6 sum_(i in C) E_i.
~~~
The charge uses only the sites and their successors. The numerical inequality follows from r<=.1 and 16/[(1+.1 sqrt(4/3))^2*21.2]>.6. A separated singleton of magnitude at least two has central |theta|>=(2-o(1))/A. Its central energy is at least 13 V_i theta_i^2, by [the global moderate-bias bound](https://github.com/eliottcassidy2000/math/commit/bd9138d49282fba5442263bac489e6f42619ea48), so it costs >2 E_i. A unit singleton costs E_i+o(n^-2) on its half-gap. The last claim follows from the geometric phase inverse, truncating at D=C log n with C large. The tail and all outside cluster effects cost O(n^(-10)) per site after summing over tours, since the phase is uniformly small on that pulse. These charge regions are disjoint when clusters are separated by gaps >2D.

## Fourier sum in the irregular window

Write w_max=max_j w_j. A size b>=2 cluster has total squared Fourier weight at most
~~~
 const * sum_j w_j^0.6 * [const D w_max^0.6]^(b-1).
~~~
This follows by specifying the start, then each internal gap and the bounded carry value. Since sum_j w_j^0.6<= n^0.4 (sum_j w_j)^0.6, the sum for b>=2 is O(D n^(.4-.426))=o(1). Large singletons vanish since sum_j w_j^2<=w_max sum_j w_j=o(1). Without a separating gap there are Omega(n/D) nonzero carries; the same global weighted charge and the binomial count make this contribution negligible.

For fixed b separated signed unit carries, their energies add with uniform o(1) error by locality; each choice of the signs contributes the same product of the w_j up to 1+o(1). The squared-weight sum at that b tends to (2 lambda)^b/b!. Indeed repeat and close-site configurations cost O_b(D w_max) in the normalized product sum. All such signed separated carries are valid and distinct, because their phase vectors by the geometric inverse stay strictly centered. The factorial tail is bounded by the exponential collection bound, as in the homogeneous proof (the summed cluster activity is bounded). Hence the likelihood second moment tends to exp(2 lambda).

## The corresponding weighted experiment

Use X=[2/(sum_j w_j)]^(1/2) sum_j |m_j| Re(conj(m_j/|m_j|) chi_j). Under the walk it has mean tending to sqrt(2 lambda). Under uniform no pulse has nonzero mean and these real parts are orthogonal with variance 1/2. For the walk, a double pulse or distinct sum/difference pulse has Fourier amplitude uniformly o(1) at a polynomial rate (use the singleton or multi-site charge, or the disjoint unit charge). Thus the individual variances tend uniformly to 1/2, and the sum of weighted covariances for pairs within 2D is o(1) by Cauchy-Schwarz on each displacement and polynomial decay.

For the walk, realize the endpoint by independent position digits, each a sum of its independent Bernoulli choices across time. For uniform comparison use independent uniform digits from 0 to A-1, whose pushforward is exponentially close to uniform. In both cases truncation of the geometric phase to D sites gives a D-dependent array with negligible error. The normalized weighted sum has variance tending to 1 in both experiments, by the preceding near-pair bound and exact independence of distant truncated pairs. Cut into blocks of size floor(n^1/5) with intervening gaps of length 2D. Choose a translation of this cutting scheme so that the sum of w_j in discarded positions is O(D n^(-1/5)); the average over translations gives this choice. The discarded normalized variance is O(D^2 n^(-1/5)) by bounded D-dependence. Each retained centered block is bounded by O(n^1/5 sqrt(w_max))=o(1); the independent-block CLT applies.

The two Gaussian limits (means 0 and sqrt(2 lambda), variance one) and the matching limiting second moment of the likelihood identify the full Gaussian experiment by the same bounded-function squared-error argument as in the [homogeneous bias proof](https://github.com/eliottcassidy2000/math/commit/bd9138d49282fba5442263bac489e6f42619ea48). This concerns finite legal ensembles and gives no height bound for a single integer trajectory.
