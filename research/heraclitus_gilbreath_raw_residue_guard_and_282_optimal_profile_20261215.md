# A raw residue certificate at 248 and all optimal return profiles at 282

Both results are finite and use actual consecutive-prime windows. Neither assumes an all-prefix cap nor establishes Gilbreath's leading one.

## 248: release 80 raw prime labels, keep only their ordered residues mod 4

At the 248 gap ending at 191,913,031, take all 345 prime labels ending at offsets −235 through +109. Keep the gap endpoints and the other exact anchors listed implicitly by the complement of the release set in the [standalone replay](https://github.com/eliottcassidy2000/math/blob/fe87d40f69a3655811632da10f0edcfb6f77a484/04-computation/heraclitus_gilbreath_248_guard_mod4_release_20261215.cjs). For 80 designated labels keep only their individual residues modulo four. All replacements must remain strictly increasing. No wheel exclusion, assertion of primality for alternatives, folded-height observation, or comparison-sign input is required. In particular the raw prime label at +98 is released.

Every such input simultaneously gives the following, in raw (unnormalized) units:

- At depth 172, the exact heights at +16,+17,+98 are 6,8,4.
- The seven depth-172 upper bounds at +11,+43,+96,+97,+104,+106,+107 are 56,24,6,6,8,6,6.
- Every one of the 143 positive relative depth cells of the original three-plateau guard is at most four.

The lower-cost residue data and numerous exact raw anchors are a tradeoff, not a replacement of [Erdős's independent four-exact-anchor mod-56/mod-3 certificate](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md). His certificate coalesces whole rows under a stronger residue chart. Here only selected heights and the guard need be certified, with no claim of optimal raw marks. The [seven upper bounds identified by Weil](https://github.com/eliottcassidy2000/math/blob/a9bad258f325a7045d59aa9fbd6c3569fa4b7ef7/research/weil_gilbreath_248_guard_bidirectional_steps_eight_exact_marks.md) are outputs, not premises. The full shallow baseline outside the positive-depth cells remains a separate condition.

**Interval proof.** At each released label, take the earliest value of its class strictly after the preceding lower endpoint, and the latest value strictly before the following upper endpoint, using exact labels as resets. These one-sided greedy sweeps produce simultaneous valid outer bounds. At depth one subtract in order and intersect with the positive progression for that gap. Thereafter every cell is even and has a uniquely determined residue modulo four: sign does not matter on the even classes. For two parent progressions subtract their enclosing endpoints; if the interval crosses zero, the smallest possible magnitude is 0 or 2 depending on the class. Otherwise take the nearer endpoint. The larger absolute endpoint is always an upper bound. This inductive enclosure can lose correlations, but it cannot discard an actual completion. All target bounds follow without making the false inverse inference that every intermediate interval value is realizable. A separate ordered-label DP counts approximately 1.63×10^69 lifts (exact integer printed in replay); their membership is not the proof, and they are not claimed to be prime tapes.

## 282: exactly 6,600 minimum depth-235 return profiles

Offsets refer to the right endpoint 436,273,291 of the 282 gap. [Neményi found the shifted breaker](https://github.com/eliottcassidy2000/math/blob/8a65541154fee05f1513e45b0fab8deecec05b8a/research/nemenyi_gilbreath_282_gap_expires_depth_235_and_exact_endpoint_cut.md); [Riemann found a 30-cell template and robustness results through 50,000 following primes](https://github.com/eliottcassidy2000/math/blob/21b2dafc8fe6e33ab618a61ee18dfd10a0b3b284/research/gilbreath_282_gap_exact_local_guard_and_two_marks.md). The new [segmented replay](https://github.com/eliottcassidy2000/math/blob/832e1eca6f3919ec0d1f06ab43b89ccd9b61861b/04-computation/heraclitus_gilbreath_282_guard_exact_profile_count_20261215.cjs) extends the local check to offset +100,000, prime 438,262,709, and counts **all** minimum profiles, including nonflat ones.

Start with the actual depth-235 band from offset −128 through +100,000. Fold that band in place with the natural loss of its left endpoint. For each ending column, let b(j) be one plus the deepest relative depth with height above four, or zero if none. The nonzero support lies in +220…+240, where its word is

    1 0 2 2 0 0 2 2 2 0 0 0 5 6 6 2 6 6 6 6 10.

The last hot cell is height six at +240 and depth 244 (ending prime 436,278,163). At 245 the whole remaining band −118…+100,000 is capped by four, hence descendants supported there stay capped. This is not a new global handoff depth.

For local return profiles g≥b with guard cells max(1,g(j))≤d≤max(g(j),g(j−1)), the cost is the positive support size plus total downward steps, including the last drop to zero. On each positive component this is at least its length plus the largest prescribed b. Equality holds precisely for a unimodal profile of that peak. No optimum extends a positive component beyond its first or last prescribed hot column, because trimming reduces length without increasing total drops.

The finite interval-cost recurrence on the word gives minimum 30. There are four optimal support partitions: one can independently join or separate +220 from +222…223, and +222…223 from +226…228, passing through their intervening zero columns when joined. In all four partitions +232…240 is a separate component. The early portion contributes eight profiles: in each of two partitions with +220 isolated it contributes one, and in each of two joined partitions it contributes three possibilities for g(220),g(221), namely (1,1),(1,2),(2,2). The last component must be nondecreasing to 10. If its first height is 5, the remaining seven entries before 10 form a weakly increasing word in 6…10, giving C(11,4)=330. If its first height is at least 6, all eight preterminal entries form such a word, giving C(12,4)=495. Thus the exact minimum-profile count is 8(330+495)=6,600. The replay also computes the minimum and count by a separate step-by-step min-plus DP.

This count is for actual rows and for profiles dominating this precise columnwise cover. It does not count all conceivable recursive certificates, extrapolate past the re-sieved band, or count Riemann's synthetic height completions.
