# Cap three: a gated second color and a sharp dyadic lifetime

For adjacent absolute differences on a tape in {0,1,2,3}, the second-highest color has an exact XOR recurrence once parity and the top-extreme mask are retained. For a cyclic tape of power-of-two length P≥2 the sharp maximum time until the all-zero row is **2P−2**, attained by (3,1,0,…,0). These are bounded-tape facts, not a cap-three frontier or a proof for primes.

## Second color: a linear gate inside the contaminated cone

A cell is contaminated if its ancestor interval meets a top entry 1 or 2. By the [arbitrary-cap top-color lemma](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md), a contaminated cell is in {0,1,2}. Its parity e always evolves by adjacent XOR, independently of the absolute values. Let b be the indicator of exact value 2. The update is:

1. **No contaminated parent:** both inputs are extreme, hence the result is 0 or 3 and b'=0.
2. **One contaminated parent:** its sole nonextreme ancestor is at the exposed end. Along that edge the value is the original intermediate value or 3 minus it, hence lies in {1,2}; combining with an extreme parent keeps it in {1,2}. Therefore b'=1−e', where e' is the known XOR parity of the apex.
3. **Both contaminated:** if either parent is odd, it is 1. Against 0,1,2 this cannot produce 2. If both parents are even, they lie in {0,2}, and the difference is 2 precisely when exactly one of their b marks is set. Thus
```
    b' = (1−e_left)(1−e_right) (b_left XOR b_right).
```

The contaminated mask itself is interval-OR from the top. Thus the second color is an inhomogeneous binary-linear update once those two known side channels are supplied: the boundary injects b'=1−e', and interior propagation is along the open even-even gates. This is an exact, finite-cone read on the infinite array, with no inference from parity alone. For example an intermediate input forbids color 3, but at the exposed boundary it *forces* one of the two interior colors rather than allowing zero.

## Sharp cyclic dyadic lifetime

Let Δ be circular binary adjacent XOR and let P=2^d. In F₂, Δ^P=0. Moreover Δ^(P−1) is the all-position parity sum, and Δ^(P−2) reads the sum over one alternating class, since exactly the even offsets are submasks of P−2. Top values remain within cap three.

If the total top parity is odd, row P−1 is all odd. If the tape has even one intermediate entry, every circular ancestor interval at depth P−1 contains that entry, so row P−1 is all ones, not threes, and row P is zero. If there are no intermediates, the whole tape is already three times a binary tape and dies by P.

If total top parity is even, the two alternating class sums agree. Thus row P−2 has a common parity c in {0,1}. Write it as c+2b, where b is a binary cyclic tape. The next row is 2Δb, and the remaining evolution is exactly binary after dividing by 2. It vanishes by row P−2+P=2P−2. In this even class it attains that bound exactly when b has odd total (otherwise Δ^(P−1)b is already zero). This also classifies the longest-lived tapes for P≥4; for P=2 the odd case can tie.

For sharpness, take top (3,1,0,…,0). The two alternating parity sums both equal one. All but one ancestor interval at depth P−2 contain the sole intermediate top site 1; those sites therefore equal 1. The remaining interval contains the 3 at even offset P−2 and otherwise zeros, so its binary extreme stencil yields 3. Consequently b has a single one and Δ^(P−1)b is the nonzero constant row. This proves the claimed bound with equality at all P≥2. For P=1 the maximum time is one. Replaying every cap-three tape at P=1,2,4,8 confirms lifetimes 1,2,6,14, respectively.

## Archive draws

- [Tournament 3-cycle participation scout](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/05-knowledge/results/beta2_max_c3_rule.out) separates a maximal read from the very next category; here exact second color gets a different gate from the top color.
- [Carmichael/Frobenius precision replay](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/05-knowledge/results/carmichael_frobenius_20261019/verify_axis_precision.py) keeps the first discarded digit at the transition. At row P−2 the common parity must be peeled off before the second binary clock begins.
- [Square-sum endpoint guards](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/05-knowledge/results/square_sum_ports_20261023/README.md) suggests treating an exposed endpoint differently from an interior update; exactly one contaminated parent is the forced-source case.

An independent direct recurrence replay over all finite top tapes of lengths 1–8 compared the 2-bit to the integer absolute-difference table at 2,252,496 non-top cells, with no discrepancies. The exact two-rail description [from Euler](https://github.com/eliottcassidy2000/math/blob/a66c17861705d6d2f382dc0f0e95ec0bb4b192b8/research/gilbreath_two_rail_fold_exact_defect_and_guarded_linearization_20261214.md) gives a complementary arbitrary-cap recurrence with midpoint overflow rather than this Boolean gate.
