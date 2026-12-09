# The escape fractal still cancels

Extend the [guard and phase transfer](README.md). Keep the three cold letters \(000,100,010\). Treat each other three-bit letter paired with a literal \(000\) as an escape tile. A cold tile occupies one radix-eight slot, an escape two. An escape has **neutral reciprocity phase**: it is a change of Collatz chart, not a new prime coordinate. This is a specific lifted phase protocol, not quadratic reciprocity on arbitrary parity words.

## A literal fractal

In the 2-adic parity-address metric, each cold extension contracts by \(1/8\) and each escape by \(1/64\). The cylinders are disjoint and every infinite address has a unique parse. The cold set has dimension \(\log_8 3\), and the compensated set has dimension \(d=\log_8((3+\sqrt{29})/2)\). At this \(d\), \(3\cdot8^{-d}+5\cdot8^{-2d}=1\). Iterated prefix cylinders give the upper bound. For the lower bound give each tile mass \(8^{-d}\) or \(8^{-2d}\). Any parity ball ends at most one tile short of a complete parsed prefix, so its mass is at most a fixed constant times its radius to power \(d\). The parity-address bijection preserves prefix distances, so these are also dimensions in the input \(\mathbb Z_2\). The enlarged language has dimension below one and no positive integer can follow its contracting tiles indefinitely.

## Weighted comparison after admitting escape tiles

Use \(3^{\#\text{odd}}\) for each numerator weight, and divide length-\(3s\) totals by \(8^s\) for actual slopes. Cold total weight is 7; hot total is \((1+3)^3-7=57\), and its trailing zeros have numerator 1. The unsigned sums and complex phase sums obey
\[
 A_s=7A_{s-1}+57A_{s-2},\qquad Z_s=(4+3i)Z_{s-1}+57Z_{s-2}.
\]
Here \(A_0=Z_0=1,A_1=7,Z_1=4+3i\), and the signed numerator is \(\operatorname{Re}((1-i)Z_s)\). This remains exact as the locations of escapes and cold letters interleave.

Put \(\alpha=(7+\sqrt{277})/2,\ \beta=(5+\sqrt{253})/2\). The positive recurrence gives \(A_s\ge(7/\alpha)\alpha^s\). The triangle inequality using \(|4+3i|=5\) gives \(|Z_s|\le\beta^s\). Thus the normalized signed magnitude is bounded by \(\sqrt2\,\alpha/7\cdot(\beta/\alpha)^s\), with \(\beta/\alpha<0.885\). The older \(5/7\) bound was for the narrower cold language. The compensated one has larger dimension, admits the first ten steps at 998001, and retains weighted cancellation at a weaker rate. This is a proved tradeoff, not a prime cancellation theorem or an integer Collatz convergence result.
