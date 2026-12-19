# Exact left-clock widths for Rules 90 and 150

The [necklace bound](https://github.com/eliottcassidy2000/math/blob/912def3fda1b1ad18090b48e2774c94717cf132b/research/hadamard-rule30-left-clock-necklace-bound.md) gives a common obstruction for four moving-left-edge automata. The affine controls have far stronger, exact widths, independent of the nonzero finite seed. A prefix of width W (including the leading 1) has least eventual period

    Rule 90:  nextpow2(ceil(W/2)),
    Rule 150: nextpow2(W).

In particular a period dividing p permits exactly W≤2·2^v₂(p) or W≤2^v₂(p), respectively. No late transient can make it smaller than the period from time zero. The first failing column is explicit: its bit changes under the p-step comparison for every time.

Measure i to the right from the leftmost live cell, and let z shift information one step toward larger i. Both rules have quiescent exterior and move the leftmost live site left by one each step. In these coordinates their updates are multiplication by U=1+z² and U=1+z+z² respectively. Let F_t encode the one-sided row as a polynomial (or formal power series) with constant coefficient 1. Put p=2^k q for q odd. Frobenius gives

    U^p−1 = ((1+z²)^q−1)^(2^k)       for Rule 90;
    U^p−1 = ((1+z+z²)^q−1)^(2^k)     for Rule 150.

The first nonzero degrees are exactly 2·2^k and 2^k, since the lowest positive power before taking the Frobenius power has coefficient q mod 2 = 1. Multiplying by F_t leaves that first degree unchanged. Thus F_(t+p)−F_t has identical first disagreement for every time and seed, and equality modulo z^W is precisely the displayed width threshold. It implies the formulas by choosing the least eligible positive p. This also handles seeds with holes near the leading bit and rules out any time-dependent transient correction.

For comparison the nonlinear Rule 30 and 210 clocks cannot be substituted directly into this polynomial calculation, nor do these moving-boundary periods constrain the stationary Rule 30 center by themselves. The affine result isolates exactly which implication in the necklace argument could be strengthened by an explicit arithmetic register.