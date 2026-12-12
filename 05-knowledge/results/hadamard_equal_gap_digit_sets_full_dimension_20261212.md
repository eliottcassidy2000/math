# Every prescribed equal-gap visit count has full Hausdorff dimension

The [one-address local-time transition](https://github.com/eliottcassidy2000/math/blob/7f49d79877532851797301e5dbc3e72a3700135a/05-knowledge/results/hadamard_equal_gap_single_address_local_time_20261212.md) distinguishes the Lebesgue-typical behavior for two, three, and at least four marked bands. The geometric size tells a different story. Under the same assumptions (fixed base p; r≥2 equal positive bands and at least one neutral residue), identify infinite digit addresses with their base-p points in [0,1]. Then:
- The set with exactly j positive equal-gap visits has Hausdorff dimension one, for every finite j≥0.
- The set with infinitely many positive equal-gap visits also has Hausdorff dimension one.

For r=2 these are statements about strict coupled wins, not just a surrogate equal-gap condition.

## Exactly j visits: arbitrarily small drift loses arbitrarily little dimension

There is one digit in {0,…,p−2} targeting each residue of the running sum modulo p−1, and an extra digit p−1 holding that residue. Give the holding digit probability ρ=1/p. Give each ordinary digit probability (1−ρ)ν(target), where ν is a positive probability law on residues chosen arbitrarily close to uniform, but with more mass on the first marked band than on the second. The running residue chain is now ρI+(1−ρ)1ν, so its ergodic theorem gives strictly positive drift to the difference between those two counts.

The multiset of conditional digit probabilities is independent of the current residue. In fact one can sample independent draws of “hold” or an ordinary target, then make the unique digit that executes each draw, so the digit-cylinder log probability obeys the ordinary law of large numbers. Its entropy rate is
```
h = H_binary(ρ) + (1−ρ) H(ν),
```
which tends to log p when ν tends to uniform.

Force a finite prefix that makes exactly j positive equal-gap visits: repeat j times the block that hits each marked band once, in order, then take B hits to the first band. Such a prefix is physically possible since all residue targets are available at each step. In the suffix use the positive-drift law. Started in the resulting fixed residue, the future difference has finite infimum relative to its starting value almost surely (positive drift and the ergodic theorem). For sufficiently large B there is therefore positive probability that the difference never again reaches zero. Restrict to that positive-probability event. The finite prefix and this restriction do not reduce the entropy lower bound h/log p for the dimension: almost every unrestricted sample has cylinder probability at most p^(−αL) eventually for each α<h/log p; on a positive-mass subset the eventual bound is uniform, and restriction/rescaling changes its constant but not exponent. An interval of length at most p^(−L) meets at most two adjacent p-adic cylinders of length p^(−L), giving the corresponding mass-distribution bound. Let ν approach uniform to reach dimension one.

## Infinitely many visits: concatenate freely chosen return blocks

From residue zero, among length-L words there are Θ(p^L L^(-(r−1)/2)) with positive equal counts, by the [return estimate](https://github.com/eliottcassidy2000/math/blob/1714e8af06636f59aa6b5a96a77a1106af7a3df8/05-knowledge/results/higher_orbit_heat_equal_gap_spacing_and_gaussian_maximum.md). After each such word append the unique ordinary digit resetting the residue to zero. That reset is neutral, so it leaves the equal counts equal. Now concatenate independently any of these length-(L+1) blocks. The accumulated counts tie positively at every block boundary. With B_L admissible blocks, the uniformly weighted block set has dimension log B_L/((L+1)log p), by the same cylinder interval bound. This tends to one as L grows, proving the claimed full dimension even in the transient regime.

Thus the recurrence threshold is a statement about the uniform measure, not about losing a dimension of digit addresses. Both recurrence and avoidance can be forced at arbitrarily small entropy cost.
