# Order-exact record excursions and conditional peak-mark resampling

2026-12-25. The [positive-tilt high-reset tariff](https://github.com/eliottcassidy2000/each-problem/commit/82294e7564ef6d92dfea37c9bd8e2f7517fc3a52) is blind to duration and peak gain. The [confined exit moment theorem](https://github.com/eliottcassidy2000/math/commit/d572ccd886230dccd9914ae7da4d472fe085ce90) gives a separate bounded-height clock. Here is an exact finite-prefix peak mark, including the limitation of resampling a *named* seed. The positive-integer shortcut T is used.

## 1. The whole high-segment order type has a polynomial horizon

There are effective absolute c,B>0 such that for integers 1<=d<=H and 0<=k<=d,

    |k ln 3 - d ln 2| >= c H^(-B).

For k>0 this is Matveev's [two-logarithm specialization](https://doi.org/10.1070/IM2000v064n06ABEH000314), with fixed rational bases 2,3 and integer coefficients bounded by H. The linear form is nonzero by unique factorization. The k=0 case is immediate. No conjecture on 2 and 3 is needed.

Let an actual finite segment y_0,...,y_H have all departure sites >=X. Let K_j be the cumulative number of odd steps and S_j=K_j ln3-j ln2. For every i<j,

    ln(y_j/y_i)=S_j-S_i + sum_(i<=t<j, y_t odd) ln(1+1/(3y_t)).

The correction lies in [0,H/(3X)]. If H^(B+1)<3cX then it is smaller than every nonzero |S_j-S_i|. Thus the complete pairwise strict order of actual heights is IDENTICAL to that of the coefficient scores S_j. This includes every record, every first minimum, every peak location and all interval comparisons in the segment, not merely the terminal height. In particular repeats cannot occur in such a segment.

This proof even works for a single pair if every departure between it stays above X. In a first-drop excursion from x>=X stop at the first strict smaller value or at H. Every departure in that censored excursion is >=X, regardless of the peak. Let tau_0 be the first j with S_j<0, or infinity. For j<tau_0 the actual height is at least x by the nonnegative correction. At tau_0<=H the same correction cannot reverse the negative coefficient sign, so the actual first drop is exactly tau_0. All comparisons up through that drop obey the theorem; the unique peak index before exit is the coefficient maximizer, and for its log gain G,

    0 <= G - max_(0<=j<tau_0, j<=H) S_j <= H/(3X).

If tau_0>H, use all j<=H. The first-drop/peak-time pair is exact, peak amplitude approximate with explicit signed error. This is a polynomial-length ordinal theorem, not a claim about random bits at that length. The archive's [unbounded tail-minimum bridge tariff](https://github.com/eliottcassidy2000/math/commit/102ffd5c452216ae6cff69bbd60003bd704ab095) has a different scope: its summed correction is controlled without a length cap, but late near-zero slopes are not decided pointwise.

## 2. Preserve a named finite seed mark and resample suffixes exactly

Fix a particular positive seed n, a prefix length a<=H, and an odd modulus m>=1. Keep the two marks x=n mod 2^a and x=n mod m. These retain precisely the seed's first a parity bits and its independent odd residue, not its whole numerical value. The parity cylinder lemma ([Lagarias, section 2](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5)) gives exactly one residue modulo 2^H for every length-H extension of the given prefix; adding the odd mark gives one residue modulo M=m 2^H by CRT. On every integer block of length M there are exactly 2^(H-a) marked seeds, one for every extension. Hence their suffix bits are **exactly uniform**, as are all coefficient-determined ordinal marks computed from them. If every seed of that block is >=X and the polynomial condition above holds, this is literally the distribution of the censored first-drop index and peak index of the actual integer excursions. The normalized log peak differs by at most H/(3X) from its fair extension. The prefix may already have completed the first drop, in which case the marks are deterministic.

More generally on an interval of W consecutive integers, each extension has floor(W/M) or ceil(W/M) representatives. For W>=2M the normalized count of the marked family differs from the fair suffix law in total variation by at most M/W (sum the per-class errors and divide by the total count). Weighted seed densities x^(-1-s) for fixed s>=0 can be treated on [X,X+W) by the monotone Riemann estimate: each residue contributes the common integral divided by M up to at most 2X^(-1-s); if W<=X the same O_s(M/W) bound follows. This recovers the fair finite-mark law at the logarithmic precision scale without changing the retained low bits or odd mark. For log-peak observables the additional error is <=H/(3X) in the Lipschitz metric. An actual threshold on gain lying within that small interval of a coefficient height needs a boundary correction, not automatic total variation equality for raw real amplitudes.

A literal fixed seed has a deterministic orbit: there is no resampling which leaves the exact full integer n unchanged. Nor does this license the independent resampling of many sequential actual record excursions, where the later seed is an output rather than a fresh uniformly selected residue. The requirement W >> m2^H remains the bottleneck between the polynomial-length ordinal statement and random-prefix transfer.

Three archive lenses: [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) preserve the source; [March two/three Vandermonde read](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95) separates independent finite marks; [coefficient-clock phase-slip logarithmic refinement](https://github.com/eliottcassidy2000/math/commit/784d84b9b91f7453484da12631858d378634db46) controls the additive correction from distinct sites. No upper bound for an individual high excursion beyond the marked horizon and no convergence claim.