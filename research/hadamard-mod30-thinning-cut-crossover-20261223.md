# Mod-30 wheel thinning: a unique balanced cut and an n^(−1/4) crossover

Shannon's [even/odd conflict-tape fluctuation theorem](https://github.com/eliottcassidy2000/math/commit/b527290403a37122a4e69786fd54df24dacb027a) uses uniform nonrepeat draws. Here replace that hypothesis by the actual independent-thinning null model on the mod-30 prime candidate wheel, allowing repeated ending labels. This connects our earlier four-prime-ending circulation and wheel thinning models without presuming that either is an actual prime sequence.

The circular ordered candidate residues are (1,7,11,13,17,19,23,29). Their decimal endings are the length-eight tape w=(1,7,1,3,7,9,3,9). Retain each candidate independently with rate p in (0,1); write x=1−p. Start at a stationary retained phase (uniform among eight). The next phase goes forward by k mod 8 with probability p x^(k−1)/(1−x^8), k=1,...,8. Observed endings are a deterministic map of the phase chain. The monotone-threshold formula for directed crossings still holds with repeated colors: a loop has zero directed crossing for any cut. For clarity use its transition-conflict path definition including loops; each selected transition is decided by whether its input color has appeared as a prior selected output, and cannot itself be selected if its input is already in the threshold after adding output. A same-color transition could be selected in the original independent-set convention if there is no previous selected output of that color, so at most ONE selected loop per color can escape the crossing formula. Removing those at most four loops makes the coarea identity exact on the remaining transitions; conversely directed crossings always form an independent set. Thus the two optimization counts differ by at most four, immaterial to all limiting results.

## Exact drift ordering

Let A={1,3}|{7,9}, B={1,7}|{3,9}, C={3,7}|{1,9}. For each direction across a cut, the stationary rate is p/(8(1−x^8)) times its polynomial with coefficients equal to number of starting phases outside the cut whose k-step endpoint is inside. Cut complement has the same rate. Direct coefficient table for degrees 0 through 7:
 A: (3,2,2,2,2,2,3,0)
 B: (2,2,3,2,3,2,2,0)
 C: (3,2,1,4,1,2,3,0)
 singleton 1 or 9: (2,1,2,2,2,1,2,0)
 singleton 3 or 7: (2,2,1,2,1,2,2,0).

Subtracting gives A−B=(1−x²)(1−x⁴), A−C=x²(1−x)², A−singletons respectively 1+x+x⁵+x⁶ and 1+x²+x⁴+x⁶. All are strictly positive for 0<x<1. Thus A is the UNIQUE maximizing unoriented cut at every nondegenerate retention rate. This is a more precise statement than a numerical wheel orientation: the winning cut is independent of thinning intensity. For fixed p, the monotone threshold optimizer minus its best static cut has bounded expectation and exponentially bounded tail by Shannon's argument on the finite phase chain (all noncentral cut means strictly separated, a monotone chain visits at most one balanced cut). The static optimum minus the A cut count has an exponentially rare non-A choice, up to reversing direction which changes the count by at most one. Consequently E optimum = n μ_A(p)+O_p(1) and the centered sqrt(n) limit is a single normal, not a positive maximum-of-three Gaussian bias.

## Exact covariance tool, and the weak-retention limit

For the uniform no-repeat d-color model, put u_S(y,z)=1[edge crosses S], m_S=E u_S, g_S(y)=E[u_S(y,Z)|y]−m_S. Its asymptotic directed-cut covariance is
 (1/4){ Cov(u_S,u_T)+2(d−1)/d <g_S,g_T>_uniform }.
Indeed the directed count differs from one-half the undirected count by a bounded endpoint term; for lag l>=1 the symmetric edge functions have lag covariance <g_S,P^(l−1)g_T>. On centered functions P acts by −1/(d−1), so sum the geometric series. In even d the balanced cuts have g=0. Sign vectors s,t of their two shores give covariance
 (1/16){(s·t)^2/[d(d−1)]−d/(d−1)^2}.
For odd d and adjacent nested maximizing cuts, u_S−u_T is supported only on edges incident with the single pivot color, with equal positive and negative counts. Its directed Brownian variance is (d+1)/(2d²). This is a separate exact signed overlap register for the no-repeat model, not a covariance assertion about primes.

For thinning with p approaching zero, the eight-state transition matrix converges to the matrix with every entry 1/8, so observed endings converge locally to independent uniform four-color values (repeats now allowed). In this limit for any balanced cut the undirected crossing indicator has mean 1/2 and conditioned on a phase still has mean 1/2. Consequently all lagged covariances vanish. For distinct balanced cuts the simultaneous crossing probability is 1/4 (two independent linear bits of the uniform difference of four labels), and their same-step covariance vanishes as well. Thus the asymptotic directed-cut covariance matrix on the three balanced representatives is exactly (1/16) I_3.

The triangular-array joint functional CLT when p=p_n→0 follows by the same finite-state martingale correction used by Shannon, now on eight phases. The centered transition operators converge to zero uniformly; the Poisson resolvents (I−P_n)^−1 on centered functions are uniformly bounded. The predictable variance average tends in probability to its limiting stationary value since uniform geometric mixing holds for all sufficiently large n. Bounded increments give the martingale CLT and Doob second-moment bounds give uniform integrability. The limit of the centered balanced cut processes is three independent standard Brownian motions divided by 4. The static and adaptive optima differ by O_P(1) uniformly near zero: all singleton/empty cut drifts remain separated below ALL balanced drifts by a fixed positive gap. Compare prefix/suffix of a chain against its sole balanced representative, and sum the exponential concentration over polynomially many flank schedules. Chains with no balanced state have the same whole-tape estimate. Bounded possible loop exceptions do not change this conclusion.

## Critical rate and exact crossover

The differences of the means just computed obey
 μ_A(p)−μ_B(p) ~ p²/8,
 μ_A(p)−μ_C(p) ~ p²/64.
They are quadratic rather than linear. In particular with p_n→0 and n^(1/4)p_n→c∈[0,∞),
 (optimum−n μ_A(p_n))/sqrt(n)  => 
 max(G_A/4, G_B/4−c²/8, G_C/4−c²/64),
 G_A,G_B,G_C iid N(0,1).
Expectation converges to the expectation of this maximum by uniform integrability of positive part and the lower bound from A. At c=0 the exact coefficient is E max G/4=3/(8sqrt(pi)); for c→∞ the limiting gap disappears, and whenever n^(1/4)p_n→∞ with p_n→0 the limit is G_A/4. This pinpoints the n^(−1/4) seam where infinitesimal sieve thinning turns a three-cut maximum into a single preferred cut. The marginal normal order persists; the adaptive gain remains bounded. This is an exact null-model crossover, not a theorem about actual prime adjacency.

## Archive roads

* [Prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation): directional current conservation removes one-sided fluxes while the present statistic uses symmetric cut weights. The same eight-cycle retains both registers, not one substituting for the other.
* [Golay centroid support](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/golay-affine-centroids): the four-ending quotient is a two-bit affine space with three nonzero cut characters; uniform difference gives their pair-independent crossing indicators, while preserving the eight phase states repairs the finite-rate correlation.
* [Rooted four-cycle line-graph reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-cycle-observations): the sign overlap square above is a Gram read on balanced cuts, not only a total count.
The historical mod-10 versus mod-30 wheel differs in the actual intermediate candidates; no claim is made for prime runs or proof of Gilbreath.
