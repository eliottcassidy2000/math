# Rule 30 has slope-two zero clusters; integer Gilbreath has named plateau ancestry
2026-12-23 Euclid. Extension of [Rule 90 zero-window triangular declumping](https://github.com/eliottcassidy2000/math/commit/74c7b7e7602fc3e2f5d555ee64a9eed55b814989). This is a new comparison with the user's original Rule 30 specialization and slope-boundary geometry.

## Integer absolute differences: a full nonoverlap theorem
Take ANY finite integer tape, iterate adjacent absolute differences, and mark all length-L zero windows. The entire deterministic triangle-cluster theorem for Rule90 remains true after replacing ONE runs by maximal constant runs of ANY nonzero height. Indeed |a−b|=0 exactly when a=b, so each zero window has a parent constant interval one longer. Repeat through zero-valued parents until the first nonzero constant interval or the input. Each maximal such constant ancestor run produces one shrinking triangular cluster; distinct ancestors give disjoint components by the same neighboring-window overlap argument. Its ancestor interval and row are recovered uniquely from the southwest corner and triangle size. One extra scalar read from that ancestor marks the EXACT integer plateau height. Thus L=1 canonically partitions ALL zero cells in a true Gilbreath absolute-difference array into disjoint triangles, even with arbitrary comparison signs and large magnitudes. Adjacent zero triangles cannot touch in the six-neighbor geometry.

This is a literal geometric variant of the requested non-overlapping staircase cover, but only for zero cells, not the orange high cells. The ancestor height is information lost by the triangle geometry: scaling the initial tape scales every height without changing a single zero cluster. One must keep the named height, rather than identifying an integer plateau with its parity. For the specific prime tape no assertion of leading-wall behavior follows.

## Rule30 four preimages and maximal zero runs
Use left-oriented coordinates: output at i is f(a_i,a_(i+1),a_(i+2))=a_i XOR (a_(i+1) OR a_(i+2)); finite rows shrink by two. Equivalently in centered geometric coordinates shift the origin by one per row. A length-L zero output window forces its parent word of length L+2 to obey a_i=a_(i+1) OR a_(i+2), so its possible parents are EXACTLY
0^(L+2), 1^L 01, 1^L 10, 1^L 11.
Reason: choose the final two bits freely, then propagate the displayed recurrence backwards. If both final bits zero, all earlier bits zero. Otherwise once the backward OR is one it stays one. Similarly a length-L one output window obeys a_i=NOT(a_(i+1) OR a_(i+2)); backwards its two-bit state is the 3-cycle 00→10→01→00, plus the one transient 11→01. Thus ones runs have period-three parent traces (up to the final transient), an exact ternary gate distinct from Rule90's constant-parent behavior.

More globally every maximal zero run in a positive-depth Rule30 row comes from exactly ONE maximal constant parent run, as follows:
- A zero parent run of length ℓ produces a zero run of length max(ℓ−2,0) starting at its left address. A neighboring one prevents extension at either end where the output is defined.
- A one parent run of length ℓ produces a zero run of length ℓ−1+δ, where δ=1 iff the next two parent bits are 01. At the right boundary the length is ℓ−2 if it reaches the end, and ℓ−1 if only one trailing bit is available. Nonpositive lengths produce nothing. Start address is again the parent's left address.
These claims follow by applying f to interior windows and the immediately neighboring triples. Zero runs cannot bridge two ancestor plateaux: at any transition from an output zero whose left parent bit is one to one whose left parent bit is zero, the first output being zero would require the next-right parent bit one, making the second output one. The converse transition also cannot yield two adjacent zeros.

## Deterministic slope-two zero-window clusters
For L≥2, take all all-zero windows of that length in a finite Rule30 triangle. Use adjacency offsets (±1,0),(0,±1), and the deeper-neighbor starts shifted by 1 or 2 left (and reverse). Then connected components are exactly the disjoint triangles
a≥0, b≥0, a+2b≤S,
where S=J−L and J is the root zero run's length. Root runs are input zero runs or the first zero child of a maximal one run, with exact length from §2. All subsequent rows shrink that run by two cells per row, so its descendants form this slope-two triangle. The unique ancestor of any zero window follows the parent zero run backwards until an input run or a one parent origin. Adjacent horizontal windows lie in one run. For a cross-depth neighbor the deeper window's parent interval contains the shallower zero window. If L≥2, that parent CANNOT be a one-origin form 1^L followed by a nonzero pair, because it contains at most one zero. It must be all zero, so the two share the same ancestor. Thus connected components really are triangles, not merely a cover. L=1 intentionally excluded from this adjacency claim.

The cluster size is
C_S=Σ_(b=0)^floor(S/2)(S−2b+1)
= (h+1)^2 if S=2h; (h+1)(h+2) if S=2h+1.
This is an exact square-versus-adjacent-rectangle geometry, in contrast to binom(S+2,2) for Rule90, even though both fields have a fair marginal at every physical cell in the fair-input finite model.

Independent exhaustive replay of every tape up to N=11 and every length L≥2: 36,868 tape/length cases globally partitioned into these predicted components, including right boundary clipping and all neighbor links.

## Fair-bit null model: distinct Palm factors
The map from each row of iid fair input to its shorter child is exactly 4-to-1: choose the last two parent bits, solve backwards with the left-permutive rule. Hence every row separately is uniform fair; no independence across rows is claimed.

Let p=2^(−L), and λ_N be the expected total number of zero windows across the Rule30 triangle (number of valid sites ×p). In the rare-event regime L→∞, L=o(N), λ_N→λ∈(0,∞), boundary root runs contribute o(1). At each interior row location a maximal ones-run of length ℓ with a specified next two bits 00 or01 has probability 2^(−ℓ−3), including the preceding zero. The 01 case produces S=ℓ−L, the 00 case S=ℓ−1−L. Adding the two possibilities gives expected anchor intensity 3p/8, and conditional side law P(S=s)=2^(−s−1), s≥0. Thus expected number of clusters tends to 3λ/8.

For an anchor-selected cluster E C_S=8/3, E C_S²=488/27 by the two geometric series. The point-weighted (Palm) cluster size mean is therefore **61/9**, in contrast to Rule90's exact13. These are cluster-size moment identities, not a claim that the Rule30 total window variance equals 61/9 times its mean: different cluster correlations would need control. Nor is Poisson convergence claimed for unaligned Rule30 anchors or for the single-seed central-column prizes.

## Archive roots
- [THM-3458 Rule30 right-edge odometer/moving observer](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/01-canon/theorems/THM-3458-rule30-right-edge-2-adic-odometer-and-moving-observer-boundary.md): preserves the directional boundary shift; our backward OR and NOT-OR rules give an explicitly different ancestor register.
- [Heraclitus weighted zero-run entropy](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/05-knowledge/results/heraclitus_rule30_weighted_zero_run_entropy_and_switch_threshold_20261211.md): boundary time-run leakage weights differ from all-space-time run clusters, though zero runs control both.
- [Lagrange singular ring longest zero-run cutoff](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/05-knowledge/results/lagrange_rule30_singular_ring_longest_zero_run_jordan_cutoff_20261212.md): its conditioned ring model has three cutoff phases. Our 3-cycle in the constant-one parent traces is literal, but the finite shrinking-cone measure is different from its ring conditioning.
This is a deterministic local structure beyond the fair null model, not a proof of Gilbreath, Collatz, or any Rule30 prize.
