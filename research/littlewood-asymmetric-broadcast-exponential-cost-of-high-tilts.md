# Near-maximal asymmetric broadcast tilts have an exponential physical-read cost

Euler's [positive binary tilted-edge bound](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) says a conditioned edge contracts by at most ρ, the maximum over the column tilt. The [branch-witness budget](https://github.com/eliottcassidy2000/math/blob/1cffd368e4758fbc6513088787073ced7862382e/research/shannon-asymmetric-broadcast-branch-witness-budget.md) and [empty-run bound](https://github.com/eliottcassidy2000/math/blob/88e42ebd418498defbef6f6e4eeacb1c1f7dbf03/research/hardy-broadcast-empty-runs-tighten-adaptive-contraction.md) say many depths must be marked to approach that scale. Marking a depth is not enough: an observation branching off near the root is itself far below that branch point. The mere ability to place a leaf there need not supply a significant tilt, even on an exceptionally favorable transcript.

Use the same positive binary channel (flip rates p and q), and put ℓ=|1−p−q|, ε=min(p,q,1−p,1−q), and ρ equal to Euler's maximum. Assume 0<ℓ<ρ<1 for the strict consequences; the inequalities below also apply when ℓ=ρ>0. Fix a deterministic observed transcript (condition on the policy's independent random coins, if any).

## Exact likelihood budget for a subtree

If r named leaves at depth k≥1 below a subtree root have been observed, their evidence contributes a likelihood ratio L at that root with
```
|log L| ≤ (ℓ/ε) r ρ^(k−1).
```
Expose the r observed values in sequence. At each step, the next conditional leaf probability under either state of the subtree root is in [ε,1−ε], since the leaf's own terminal noise remains independent until its bit is read. The two probabilities differ by at most ℓρ^(k−1), by Euler's path contraction, with the last edge untilted. The logarithm changes by at most the difference divided by ε. Apply this also when the observed outcome is zero, then sum the log likelihood increments. An adaptive choice creates no extra event after a transcript is fixed: that transcript prescribes a fixed list of named leaf values, and these constraints in the subtree are exactly the evidence entering its likelihood ratio.

In particular a log tilt of constant magnitude c at depth k needs at least cερ^(1−k)/ℓ actual reads, even on a transcript chosen for its luck. This is a physical-read requirement, not a restriction on abstract unary fields.

## Consequence on a full unread path

Suppose a policy has already read at most m depth-n leaves and is about to read an unread depth-n leaf. Let d be the absolute change in its conditional probability of 1 as the root state changes. An edge with downstream evidence ratio L has contraction at most min(ρ, ℓ exp(|log L|)). To see the second entry, write the original two output odds as u and v. The log derivative in L of L/((1+uL)(1+vL)) with respect to log L is between −1 and 1.

Choose any integer 1≤K≤n. On child vertices with remaining depth k≥K, use the second bound and the likelihood budget; the sum of |log L| along those vertices is at most (ℓ/ε)mρ^(K−1)/(1−ρ). On the remaining path use ρ except that the last edge contributes exactly ℓ. Therefore, uniform over transcripts,
```
d ≤ ℓ^(n−K+1) ρ^(K−1) exp[(ℓ/ε)mρ^(K−1)/(1−ρ)].
```
Choose K=1+ceil(log(m)/log(1/ρ)) when this is at most n (for m≥1). The exponential factor is bounded by a channel constant. Equivalently, if m≤ρ^(−(1−α)n) for a fixed α>0, the maximum possible one-read influence is at most a constant times ρ^n(ℓ/ρ)^(αn), an exponential penalty relative to the unrestricted product bound. Consequently a subexponential approximation to the per-edge maximum already needs at least ρ^(−n+o(n)) earlier reads. The new restriction is quantitative even if reads are placed at every branching depth.

This does **not** identify the asymmetric reconstruction exponent. The known mutual-information obstruction is on the larger ρ^(−2n) scale, where this pathwise refinement alone does not close the gap. The next test is to use the local r counts along the stem rather than only their common upper bound m, and average the conditional information over entire transcripts. The lesson matches the [Gilbreath observation-budget distinction](./littlewood-gilbreath-exact-fifteen-pin-frontier-inverse.md): a permitted abstract report is not automatically available at the same price from physically named reads. This is a transfer of the cost distinction, not a probabilistic model for primes.
