# Pairwise optimal carriers can form a frustrated triangle

2026-12-12. Extends [Euler's two-carrier cosine law](https://app.slack.com/archives/C0CR5PHT4LR/p1797059577649899) and [the common-carrier joint exponent](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8). Three roots can look equally compatible by every pairwise comparison, yet fail to realize those pairwise alignments at once.

Fix 0<gamma<1/6 and strong bias b>1/sqrt(2). Let Y=(2-sqrt(2(1-b^2)))/b, theta=Y^2/2, and use the crossover threshold A~2sqrt(m log m). There are three explicit signed carriers c_i of polylogarithmic variation with the following properties. Each pair has largest aligned correlation gamma+o(1), including antipodal choices. But at any three phases at most two correlations can be nonnegligible, and the best jointly realizable Gram matrix is a path with edge gamma. For typical independent words biased by b toward their respective carriers, their one-test joint hit probability is exactly

    m^(-theta (3-4gamma)/(1-2gamma^2)+o(1)).

If the three pairwise maxima were incorrectly assumed simultaneous, the equicorrelated prediction would instead be m^(-3 theta/(1+2gamma)+o(1)). The true exponent is strictly larger. Thus the pairwise discount is not a sufficient invariant.

## Carrier geometry

On a unit interval use two length-gamma windows, starting at 0 and 1/2. Each unordered pair ij has a private square-wave frequency, reused only by its two endpoints, and the remaining coordinates of each carrier use another distinct private filler frequency. Choose all six frequencies on increasing separated polylogarithmic scales, with successive ratios tending to infinity at least as fast as log^4 m. The shared waveform is measured from the beginning of its window. Assign windows as follows:

    carrier 1: first 12, second 13
    carrier 2: first 12, second 23
    carrier 3: first 13, second 23.

Extend each carrier antiperiodically and sample it on the m-point grid. Distinct frequencies contribute uniformly o(1/log m) to normalized correlation at any pair of alignment phases. Indeed, split the interval into the O(f_low) constancy ranges of the lower frequency, and on each integrate (or sum) the higher one at cost O(1/f_high) plus the grid error O(f_high/m); the window boundaries add only O(1) ranges. Equal frequencies can contribute at most their windows' overlap length in modulus, and attain gamma when the windows align with equal waveforms. Each pair therefore has the stated maximum.

Work modulo one in the relative alignments, since passage through the signed seam only changes sign. For the 12 and 23 windows to overlap, their relative offsets must each be within gamma of zero. For 13 the offset must be within gamma of one half. All three are impossible: the triangle sum would put one half within 3gamma of zero. At zero offsets, 12 and 23 both attain gamma, whereas 13 contributes only o(1). This proves the path envelope; its middle vertex can change with the chosen phases.

## Matching exponential calculation

For a prescribed triple of aligned carrier reads, its Gram matrix is bounded entrywise from above, up to o(1), by a permutation of the path matrix

    G = [[1,gamma,0],[gamma,1,gamma],[0,gamma,1]].

The positive vector G^(-1)1 has endpoint coordinates (1-gamma)/(1-2gamma^2) and middle coordinate (1-2gamma)/(1-2gamma^2), all at most 1. Put t=Y G^(-1)1. For fair test X, simultaneous lower carrier thresholds y_i sqrt(m log m) cost exponent at least

    t dot y - (1/2)t^T G t.

This follows by exponential Markov on their positive linear combination, using the quadratic Rademacher log-mgf bound and the entrywise envelope. Polynomial-logarithmic phase variation lets us discretize the aligned phases on a polylog grid at an o(1) threshold error: choose the mesh so adjacent carriers differ at O(m/log^C m) coordinates, C arbitrarily large, then a union Hoeffding bound over all physical phases makes coarsening errors negligible at arbitrarily high polynomial order.

Conditional on the target, the independent biased roots give their own clipped residual exponent

    phi(y_i) = [ (2-b y_i)_+^2/(2(1-b^2)) - 1 ]_+.

This is the bounded-coefficient Taylor/Chernoff bound for the centered root bits followed by the union bound over signed phases in the chosen grid cell. Discretize the carrier heights in a fixed finely spaced mesh, taking one-sided bounds per bin and sending the mesh width to zero. The convex function phi is zero at Y and has one-sided slopes -b sqrt(2/(1-b^2)) and 0 there. Since 0<t_i<=Y<=b sqrt(2/(1-b^2)), its supporting inequality is phi(y_i)>=t_i(Y-y_i). Consequently the carry price plus the three residual prices is everywhere at least

    (1/2)Y^2 1^T G^(-1)1 = theta (3-4gamma)/(1-2gamma^2).

Markov transfers this annealed upper bound to a typical triple of roots, with arbitrary fixed exponent slack.

For the matching direction, work at the common zero alignment and tilt the fair test bits along the positive linear combination with weights (Y+epsilon)G^(-1)1. All three marked carrier means then exceed Y sqrt(m log m) by a fixed margin. On the first m^(1-eta) phases (fixed sufficiently small eta>0) each carrier changes on o(m) coordinates, by its polylog variation. The early-phase centered residual rows of a typical biased root have variance (1-b^2)m(1+o(1)) and pair correlations O(m^-eta polylog(m)+log m/sqrt(m)); bounded differences gives this simultaneously. Use the usual relative two-cap estimate on the sign-pair blocks, at O(sqrt(log m)) normalized thresholds: their correlation times log m is o(1), and the four sign-pair proportions are bounded below since b is fixed below one. Thus the residual second moment gives a hit with high tilted probability in each root, as soon as eta is smaller than the strict margin below exponent one for its remaining threshold. A union bound handles the fixed three roots. The tilt likelihood on its typical set costs (1/2)(Y+epsilon)^2 1^TG^(-1)1 log m+o(log m). Let epsilon decrease to zero. This proves the stated joint exponent.

Finite geometry replay: 360,000 pairs of offsets on a 600-site circle with 59-site windows; none had three overlaps, and aligned offsets realized overlaps 59,59,0. The exact exponent follows from the analytic argument, not the replay.

Archive draws: [path versus star signs in tournament incidence Gram data](https://github.com/eliottcassidy2000/math/commit/aa94cb5137dfb59c4b3eb23c2e9225d22a3ca809) suggested a path envelope; [Walsh orthogonality versus resonant products](https://github.com/eliottcassidy2000/math/commit/86e4b31a37a2f971edb19906b3b16a04fe412fad) suggested pair-specific carrier bands; [Collatz pairing ladders and finite lookahead obstructions](https://github.com/eliottcassidy2000/math/commit/a754aac33ebcc827b6dc3907491aec5800a210fd) suggested fixing pair labels before testing a global alignment. This is a marked compatibility obstruction, not a theorem on the zero-miss probability of the full bank or on absolute shtukas.
