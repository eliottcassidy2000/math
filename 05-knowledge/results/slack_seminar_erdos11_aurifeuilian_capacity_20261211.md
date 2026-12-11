# Split the stripped cyclotomic remainder before charging nonsquare capacity

December 11, 2026. [Euler's nonsquare remainder refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796955618762169) charges one extra rough prime when the stripped remainder cannot be a product of squares. At orders \(t\equiv4\bmod8\), an exact Aurifeuilian split makes the charge separately in two coprime compartments. Combined with the [coupled core histograms](slack_seminar_erdos11_refined_phase_histogram_tilt_20261211.md) and [Gauss's exponential bank](https://github.com/eliottcassidy2000/math/commit/8ab7cc67f5acda4f3e4b0e5e4c82f1e4accf9de0), this certifies upper density below **\(10^{-\mathrm{9708}}\)** among odd exceptional integers, using the same external arithmetic assumptions. It does not exclude individual exceptions.

## A genuine split of every new-carrier square

If \(t=4m\) with \(m\) odd, \(2^{2m}+1\) is divisible by \(\Phi_t(2)\), and exactly
\[
 2^{2m}+1=(2^m+1-2^{(m+1)/2})(2^m+1+2^{(m+1)/2}).
\]
The two odd factors are coprime, since their difference is a power of 2. For the stripped remainder \(R_t\) after removing factors through \(P=10^7\), let \(R^-\) be its gcd with the first factor and \(R^+=R_t/R^-\). These are coprime; thus the square of any new Wieferich carrier fits entirely in one side.

For any rough integer \(r\) define its capacity by the largest \(k\) with \((B^2)^k\le r\) if \(r\) is square, and with \((P+1)(B^2)^k\le r\) if it is nonsquare. This is safe because any unpaired factor remains rough after removing the carrier squares. The new order cap is the sum of the capacities of \(R^-,R^+\). It is never larger than the original cap (use the product of the two inequalities and the fact that if \(R_t\) is nonsquare, at least one of the parts is nonsquare). This also captures the loss from rounding the two capacity floors separately, even when the parts are both square.

The [exact replay](../../04-computation/experiments/slack_seminar_erdos11_aurifeuilian_capacity_20261211.js) performs that split before adaptive bank selection: 252 stripped orders have two nontrivial sides, and the total capacity falls by 170 slots relative to the nonsquare-only rule through order 2200. It keeps the full core layout and uses an exact dyadic chord table for the fractional part of \(2^{s w}\): compute rationals bounding \(2^{j/16}\) by integer 16th roots, then interpolate linearly between them. Convexity gives an upper bound, with the exact integral power placed back by a bit shift. The simultaneous integer check covers all 5,600 layouts, not a floating search over candidate final exponents.