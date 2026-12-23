# Even/odd second-order cut transition for random colored conflict paths

## Setup and main theorem

Continue the peer's threshold/coarea law: an internal path vertex at transition a->b conflicts with a later transition c->e precisely when b=c. For a color tape X_0,...,X_n with adjacent colors distinct, let A_n be the maximum independent set of its n transition vertices. Adding the two word path endpoints changes the result by at most two. Let C_S(j)=1[X_(j-1) notin S, X_j in S], for a subset S of d named colors.

For any deterministic tape, A_n is exactly the maximum sum of C_{S_j}(j) over NONDECREASING chains S_1 subset ... subset S_n (inclusion may be equality). Indeed every independent choice gives the threshold sets of outgoing colors selected so far, and conversely all directed crossings of a monotone chain form an independent set. Write B_n=max_S sum_j C_S(j).

Now choose the explicit random model in which X_0 is uniform and each next color is uniform among the other d-1 colors, d>=3 fixed. This is NOT asserted for consecutive prime endings. Write mu_S=|S|(d-|S|)/(d(d-1)), mu*=floor(d^2/4)/(d(d-1)), and let W_S(t) be the joint Brownian limit of n^(-1/2) sum_{j<=nt}(C_S(j)-mu_S). The paths are a finite-dimensional correlated Brownian motion (some correlations are exact).

**Even d:** A_n-B_n has a uniform exponentially bounded tail (in particular uniformly bounded expectation). There is precisely one maximal-size cut in any monotone chain that reaches a maximizing size. Hence

    (A_n-n mu*)/sqrt(n) -> max_{|S|=d/2} W_S(1).

**Odd d=2m+1:** a maximizing chain can switch ONCE from a cut S of size m to a superset T of size m+1. The exact limiting value is

    (A_n-n mu*)/sqrt(n)
      -> max_{|S|=m, T superset S, |T|=m+1}
          sup_{0<=t<=1} [W_S(t)+W_T(1)-W_T(t)].

The limiting distribution of B_n is max_{S optimal} W_S(1). For odd d the expected second-order improvement over B_n is strictly positive; thus the adaptive gain is order sqrt(n), versus order one for even d. This is a genuine parity transition of the same exact finite path model, not a claim of parity-dependent prime randomness.

## Deterministic optimization and functional limit

For each monotone chain there are at most d+1 nonempty intervals. Define W_{n,S}(t) by the normalized centered prefix sum, with linear interpolation. The objective decomposes into n times the sum of interval lengths multiplied by mu_S, plus sqrt(n) times the sum of increments of W_{n,S}. The difference between the best and second-best mu is strictly positive. Thus any optimizing chain spends O_P(sqrt(n)) time in nonmaximizing states, because a static optimal S gives n mu*+O_P(sqrt(n)) and every chain has at most d+1 increments. By stochastic equicontinuity of W_n, the increments on those o(n) intervals give o_P(1) after normalization. Their drift loss can only decrease the objective. Eliminating them gives the upper bound by the optimal-cut chains, while choosing any chain of optimal cuts gives the matching lower bound through integer-rounded switch times. There are finitely many chains and the continuous sup functionals are continuous in uniform norm. This proves the two displayed weak limits.

For clarity the required functional CLT is elementary in this model: for any bounded function f of an oriented transition with stationary mean mu, let g(x)=E[f(x,X')|x]-mu. On centered functions the transition matrix is -1/(d-1), so h=(d-1)g/d solves (I-P)h=g. The sums of f-mu+h(X_j)-h(X_(j-1)) are a bounded-increment martingale, with the difference from the original sum a bounded telescoping correction. The stationary finite chain is ergodic, so conditional covariance averages converge to their constant means; the bounded martingale functional CLT applies jointly. Doob's second moment bound gives uniform integrability of the normalized suprema. Both optimized centered quantities are bounded in absolute value by a constant times those suprema, so their expectations converge too.

For odd d, select any nested optimal S,T. The difference W_S-W_T has nonzero variance: the difference of the corresponding undirected crossing indicators is a nonzero symmetric edge function of mean zero. If its martingale variance vanished, it would be a coboundary h(x)-h(y) on every permitted directed edge, impossible for a nonzero symmetric function. Directed cuts differ from one-half the undirected count by an endpoint telescoping term, which vanishes at sqrt(n) scale. Conditional on the full vector of Brownian endpoints at time 1, W_S-W_T contains a nondegenerate independent Brownian bridge. Its supremum can exceed any finite bound with positive conditional probability, in particular the global best static endpoint less W_T(1). The switched limit is always at least the static max (switch at 0 or 1), and strictly exceeds it with positive probability. Uniform integrability proves a strictly positive limiting expected sqrt(n) gain.

## Stronger finite-tail bound for even d

Let delta>0 be the gap between the optimal and any nonoptimal cut rate. For an even d chain visiting an optimal cut S, only its prefix and suffix can use nonoptimal cuts. Compare each of these flanks against using S throughout. For a predetermined flank of length l using at most d+1 constant segments, all differences f_j=C_{T_j}-C_S have stationary mean <=-delta. The preceding martingale correction applied segment-wise has boundary error O(d), independent of l (each correction is bounded). Azuma-Hoeffding therefore bounds the probability that its cumulative advantage is nonnegative by C exp(-c l), with positive constants depending only on d. This also holds for any starting color, so both the prefix and the suffix are covered.

At length l, the number of candidate chains and switch schedules is at most C_d(l+1)^d. Union over all flank lengths >=x/2, all optimal S, and both endpoints. If A_n-B_n>=x, at least one flank has advantage >=x/2 and hence length >=x/2 (each step advantage <=1). We obtain C'_d exp(-c'_d x). If a maximizing chain visits no optimal cut, compare its whole tape to a fixed optimal S, use the same estimate with l=n>=x. Thus the exponential bound holds for every n without a logarithmic loss from a union over arbitrary internal intervals.

## Four-color exact fluctuation

For d=4, there are three unoriented 2+2 cuts. Every unordered transition crosses exactly two and misses one. Conditional on the current color the missing cut is uniform on three labels (the three possible next colors give different omitted cut labels), hence successive missing cut labels are i.i.d. Let M_1,M_2,M_3 be their multinomial counts. The larger of two directed counts for a fixed cut is the ceiling of half its undirected crossing count: their difference telescopes to the two endpoints and has magnitude <=1. Consequently

    B_n=ceil((n-min_i M_i)/2) + O_P(1),

where the O_P(1) only allows the possibility of a nonbalanced cut winning; the same exponential argument for static nonoptimal cuts shows this event is exponentially rare. In fact the displayed ceiling is the exact balanced-cut maximum on every tape.

The multinomial CLT now gives

    (A_n-n/3)/sqrt(n) -> (max_i G_i - mean_i G_i)/(2 sqrt(3)),

where G_i are three independent standard Gaussian variables. Consequently

    E A_n = n/3 + sqrt(3)/(4 sqrt(pi)) sqrt(n) + o(sqrt(n)),

since E max_{i<=3} G_i=3/(2 sqrt(pi)) by Gaussian integration by parts. This gives an exact second-order null baseline for four ending labels {1,3,7,9} after explicitly excluding repeated adjacent labels; a real prime tape need not satisfy that conditioning or any CLT. In particular one should not infer prime pseudo-randomness from the formula.

## Small independent implementation check (illustrative simulation, not evidence needed for proof)

DP keeps the mask of previously chosen outgoing colors and only chooses transition a->b if a is absent, then adds b. For 2,000 random length-500 four-color tapes mean adaptive-minus-static gain 1.7615 (maximum 8); at length 2000 in 1,000 tapes mean 1.932 (maximum 9). For 1,000 five-color length-500 tapes mean gap 5.848 (maximum 14). Random samples are illustrative; the theorem and constants derive from the exact optimization and martingale argument.

## Archive routes

* [Anchored prime mismatch spectral filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-prime-mismatch-exact-drift-and-spectral-filter.md): exact centering in prime rank must precede spectral analysis. Here the cut drift is exactly mu_S and the fluctuation is explicitly modeled; actual prime drift/covariance requires separate arithmetic.
* [Complement-class Gram charges of the balanced deletion clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): grouping a state and complement retains exact overlap cost; here the four-color three-class complement quotient yields the multinomial law, rather than just a total crossing average.
* [Affine prime prefix cap and common start](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-prime-prefix-cap-and-common-start-transition.md): local admissible blocks do not imply a shared starting position. Here one monotone threshold chain is the actual common witness, and the even/odd distinction is whether two maximizing cut states can be nested.

Scope: exact model theorem for nonrepeating uniform Markov color tape; no prime adjacency or unrestricted Erdős conjecture is established. The same optimal-chain limit applies to any stationary tape with joint continuous functional CLT for the directed-cut counts and strictly separated cut means, and the finite exponential comparison to even models with uniform negative-drift concentration.
