# Exact high-shell first-exit split on both signed odd Collatz rails

Use the [floor-itinerary same-shell census](https://github.com/eliottcassidy2000/math/commit/1c041b33fda8df6a7ac97d0392caf7ace0783e8c), which extends the [absolute-shell construction](https://github.com/eliottcassidy2000/math/commit/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177). This classifies exits by their physical direction, not just the number of losing seeds.

Fix N and either sign. In a shell [B,2B) let the residue class of surviving odd seeds through N steps be kept, and write S_i=floor(i log2 3), lambda_i=3^i/2^S_i, L_i=2/max_(1<=j<=i) lambda_j (with L_0=2). Put a=S_(N+1)−S_N, and f=(L_(N+1)−1)/(L_N−1). As B tends through powers of two, conditional on survival, the probabilities of the next outcomes are exactly

    below the original seed:  2^(-a)
    still above seed in shell: 2^(-a) f
    leave through top:         1−2^(-a)(1+f).

Proof. The remaining seed cylinder is a fixed arithmetic progression intersected with an interval [B,L_N B+O(N)). Along consecutive progression indices the odd physical endpoint at step N advances by exactly 2·3^N. Thus for any fixed v>=1 the subset with next valuation v is precisely one class of those indices modulo 2^v. Its limiting frequency is 2^(-v), independently of the normalized starting mantissa x/B in [1,L_N]. At v>=a+1 the homogeneous next multiplier is at most lambda_(N+1)/2<1 and the affine error is negligible uniformly in this whole tail: the actual next endpoint decreases with v and v=a+1 already lies below x in high enough shells. At v<a the multiplier is at least 2lambda_(N+1)>2, so the next endpoint is above 2B for every survivor. At v=a the next multiplier lies strictly between 1 and 2, so no seed crosses below its root; divide the upper cutoff of the next affine chart by B to obtain L_(N+1). The finite rational boundary changes only O_N(1) seeds in the named progression. Consequently the three limiting fractions have discretization error O_N(1/B) on the conditional shell distribution.

In particular on a nonrecord step f=1: if a=1, the limiting split is half down, half stay, and none up; if a=2, it is one quarter down, one quarter stay, and half up. A new rotation record reallocates some of the stay mass to upward exit, without changing the down mass. This is a statement about the limit over shells at fixed N, not an independent step model or a global Collatz proof.

Archive comparisons: [the first-handoff physical cutoff](https://github.com/eliottcassidy2000/math/commit/cb00091b2d1242d962a51945a451790610323014) retains the root mark, [the exact return clock](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed) separates duration from the last endpoint, and [the sharp chart-return bit cost](https://github.com/eliottcassidy2000/math/commit/5f12f0fa6f3295d2c61d40439fe8307e067039a7) likewise distinguishes a normalized phase interval from the actual integer lift.
