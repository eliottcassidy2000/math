# Erdős #50: every prime-exit order and the integer crossover

Extend [marked entrance weights](kaczynski_erdos50_first_entrance_weights_and_five_prime_pareto_20261211.md) and [Shannon's pair correction](shannon_erdos50_first_entrance_two_prime_correction_20261211.md). Conditional on vacancy through T≥R, write P_R(s) for the probability that later selected primes push below the interval, with s=T/R and L=log R. For every fixed integer m≥2, uniformly on m−1≤s≤m,

    P_R(s) = C_m(s) / L^m + O_m((log L)^(m+1)/L^(m+1)),
    C_m(s) = (1/m!)∫_{0<u_i≤1/s, ∑u_i>1} ∏ du_i/u_i.

At s=m the m coefficient vanishes and the next sector gives the positive coefficient C_(m+1)(m). More precisely there is an integer-boundary crossover: uniformly for bounded real ξ, if s=m−ξ L^(−1/m), then

    L^(m+1) P_R(s) = C_(m+1)(m) + (max(ξ,0))^m/(m!)² + o(1).       (1)

Thus a nearly saturated m-prime exit and an ordinary (m+1)-prime exit both matter in a particular shrinking window; simply taking a ceiling of T/R loses a term. This is still a tail kernel for individual entrances, not a solution to the remaining aggregate sum.

## Selection and geometric estimates

Set w_q=−log(1−1/q)/(−log(1−1/R)). Vacancy leaves the independent weights w_q, q>T, selected with probability 1/q, and exit is sum >1. Replace w_q by R/q+O(R^(-1)); uniformly on the medium region w_q≥η=L^(−2m−10), primes are in [R,O(R/η)]. Set δ=L^(-2). The expected sum of smaller weights is O(η/L), by dyadic summation and Chebyshev; the probability it exceeds δ is o(L^(−m−2)). The expected number of medium selections is O(log L/L), and the (m+1)st or (m+2)nd factorial moment bounds multiple-hit errors below. Counting unordered sets costs the factorial, not an additional permutation weight.

The quantitative prime number theorem, for example [the explicit prime-error estimates of Johnston and Yang](https://arxiv.org/abs/2204.01980), gives uniformly on this range that the prime measure ∑_q (1/q)δ_(R/q) differs on every interval from du/[u(L−log u)] by O_m(poly(L)exp(−c√L)). This also controls the fixed r-fold measure on boxes cut by a sum threshold and individual cutoffs: replace one coordinate at a time; for fixed other coordinates its admissible interval is a half interval intersected with the cutoffs. The total one-coordinate errors multiply at most fixed powers of O(log L/L). Diagonals of repeated primes cost O(poly(L)/R). Changing the sum threshold by O(δ+1/R) changes the truncated logarithmic volume by O_m(δ(log 1/η)^(r−1)) whenever that threshold is near 1: split according to a coordinate ≥1/(2r), and integrate that coordinate over the thin band.

For s≥m−1, in a successful m-tuple with one coordinate u<η, the other m−1 coordinates must each be within u of their common cap 1/s, or their sum cannot exceed 1−u. For η sufficiently small they are bounded below; integrating du/u times O_m(u^(m−1)) bounds the omitted volume by O_m(η^(m−1)). In particular C_m is finite even at the lower integer endpoint. Truncating the weights' density denominator to L makes a relative O_m(log L/L) change. A group of m−1 medium jumps can only reach 1−δ if every jump is within O_m(δ+R^(-1)) of the cap, even at s=m−1; counting these sets costs O_m((δ/L)^(m−1)) plus exponentially small terms. This is O_m(L^(−m−1)) since m≥2. Smaller groups cannot matter.

Consequently configurations with m medium jumps give the stated integral up to O_m((log L)^(m+1)/L^(m+1)); more than m have at most that error mass. This proves the first formula on the closed sector. The scale-invariant intensity du/u is the same elementary intensity as in [Arratia–Barbour–Tavaré](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf), but here it is a shrinking-intensity, marked arithmetic limit.

## Proof of the crossover

For s within O(L^(−1/m)) of m, groups of at most m−1 cannot reach 1−δ. For an m-tuple close to the upper corner use t_i=1−s u_i. When s≤m, the successful region is ∑t_i<m−s, all t_i≥0, and ∏du_i/u_i=∏dt_i/(1−t_i). Therefore

    C_m(s) = (m−s)^m/(m!)² · (1+O_m(m−s))   as s rises to m.

It is zero for s≥m. The δ threshold enlargement, and the O(1/R) approximation of individual jumps, change that corner volume by O_m(δ(|m−s|+δ)^(m−1)), which is o(1/L) in this window. Here every near-corner coordinate stays uniformly away from zero, so replacing denominators by L costs relative O_m(1/L). Hence the expected number of qualified m-subsets is (max(ξ,0))^m/(m!)² · L^(−m−1)+o(L^(−m−1)).

For (m+1)-tuples keep the medium cutoff. Shifting the cap from 1/s to 1/m moves at most O_m(|s−m|(log 1/η)^m) truncated logarithmic volume (the changed coordinate is bounded below). This is o(1), even on the side s<m where the untruncated volume could diverge from an already qualified m-subset. At s=m the omitted volume is O_m(η^m) by the small-coordinate argument above. The δ-threshold error is o(1) too. Thus the expected count of qualified (m+1)-subsets gives C_(m+1)(m) L^(−m−1)+o(L^(−m−1)).

There is no double-counting at this order. The chance an already-qualified m-subset is accompanied by one more medium selection is bounded by its expected count (use the enlarged threshold) times the fresh medium intensity, which is o(L^(−m−1)). At least m+2 medium selections have probability O_m((log L)^(m+2)/L^(m+2)); their contributions to the expected qualified (m+1)-count are bounded by that same factorial moment up to a fixed factor. Below these multiplicities the candidate sets are unique. This proves (1), including the approach from either side.

## Archive draws

* [Free exponential-jump factorial law](../../07-reflections/the-factorial-law-is-the-free-exponential-poisson.md): use the jump measure first, and let factorial weights follow from unordered selections.
* [Burnside perturbation crossover](../../07-reflections/burnside-perturbation-deep-structure.md): when a leading coefficient vanishes, balance it against the next exact order rather than extrapolate one term.
* [Five-atom Mellin outer edge](cauchy_five_atom_mellin_outer_edge_and_phase_parity_20261210.md): the extremal boundary comes from simultaneous saturation; retain the simplex of deficits rather than each coordinate's independent upper bound.
