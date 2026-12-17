# Which prime digits survive at an exact Mondrian square-ladder layer?

The [exact critical-layer law](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md) keeps the suffix valuation when counting a CDF. Conditioning on a *single* exact layer instead gives a marked limit: an explicit truncated geometric law and a fair two-way choice except where the two boundaries coincide.

Fix a prime p>24. With the notation of the linked note put J=floor(log_p n), V=v_p(n), B=b_p(m), and E=max(B,J+V−B). On a full prime block include the first endpoint temporarily, with V capped at J as in the source. Let h be an integer, r=2h−J≥0, and a=J−h. At E=h:

* V=k lies in 0≤k≤r.
* For k<r the two possible B values are h and a+k. For k=r they coincide, so there is one value.
* Call the first value horizontal, the second vertical, and retain a separate tie mark when they coincide. The mark refers only to which term determines E at one prime, not to which geometric dimension sets the globally normalized side.

Let C_s(x) denote the probability of x plus states in s steps starting at plus, with the stay probability (p+1)/(2p). Extend it by zero outside 0≤x≤s. The exact mass at any admissible pair (k,b) is

    p^(−k) C_(J−k)(b−k) − p^(−k−1) C_(J−k−1)(b−k−1),

where the second summand is omitted for k=J. This follows by subtracting the two successive valuation tails in the source. There is no independence assumption between B and V. The exact-layer support is a boundary of the integer interval [a+k,h], not its interior. The artificial endpoint has E=J, so it does not affect any of the limits below.

**Fixed r and growing r=o(√J).** Along the allowed parities, the entire conditional distribution on named pairs is, in total variation, asymptotic to assigning **one weight p^(−k) per admissible marked pair**. The normalizing weight is

    Z_r = 2 Σ_(k=0)^(r−1) p^(−k) + p^(−r).

For fixed r, the limiting chance of a tie is p^(−r)/Z_r. For example, the cheapest even-J layer has a forced tie and V=0. The cheapest odd-J layer has two V=0 branches, weight 1 apiece, and one V=1 tie, weight 1/p: the tie probability is **1/(2p+1)**, not 1/p. If r→∞ but r=o(√J), the tie disappears, V converges to geometric with probabilities (1−1/p)p^(−k), and the two orientations become fair independently of V in the limit.

Proof of uniformity: for every admissible pair, the step length is J−O(r) and the displacement from its midpoint is O(r+1); hence the finite-state aperiodic local central limit estimate in the source is c_p/√J·(1+o(1)), uniformly for both terms when r=o(√J). In the Fourier proof the phase for the displacement tends to one uniformly on each bounded Gaussian window, and the Gaussian tail is a uniform bound. Consequently every pair has mass (1−1/p)p^(−k)c_p/√J·(1+o(1)) uniformly; sum or normalize these nonnegative weights. This gives both the total variation statement and the exact-layer prefactor. As a check, it agrees with differencing the source CDF at r and r−2, with the negative-r CDF taken as zero.

**Finite independent replay.** For (p,J)=(3,8),(7,5),(29,3),(31,3), enumerate odd m in [p^J,p^(J+1)) and choose n=m,m+1. Compute B by the parities of floor(m/p^i) for i=1,…,J, cap V at J, and tally the joint counts in (h,k,b). Independently compute C_s with two integer arrays: start U[0]=1,D[0]=0; at the next step use U'[b+1]=((p+1)/2)U[b]+((p−1)/2)D[b] and D'[b]=((p−1)/2)U[b]+((p+1)/2)D[b]. The predicted count is (p−1) times the difference of the two indicated integer-array coefficients, restricted to the stated boundary. All 1997 triples tested, including impossible states, matched 1,690,586 sampled integer inputs. The two small primes are checks of the digit model only. This analyzes a particular square ladder; it is not an estimate of all optimal tilings.
