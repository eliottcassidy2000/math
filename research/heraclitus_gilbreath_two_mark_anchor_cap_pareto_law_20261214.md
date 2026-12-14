# A Pareto law for the cost of two marked factor certificates

**Derived from the stated prime-launch Pareto limit.** Keep the hypotheses of [Parmenides' joint least-factor law](https://github.com/eliottcassidy2000/abstract-structures/blob/ded2fcaad761e60de94119ad0a034341b1cbd28c/abstract-concepts/gilbreath-prime-launch-least-factor-pareto-marks.md): fixed admissible mask A, H→∞, max A≤B≤H, B log H=o(log X), prime launch from [X,2X] with all named labels H-rough and the actual next prime above P+2B. Fix a real b≥1. Anchor magnitudes must be strictly below H^b; since H^b=X^o(1), this is more restrictive than the launch cap for large X.

For large H the target labels are pairwise coprime: a common prime divides the bounded half-gap difference. By the [private-packet packing rule](https://github.com/eliottcassidy2000/math/blob/3ab69c613c9ab603ec31e3bb19e7a6dc08ae6e62/research/heraclitus_gilbreath_marked_anchor_matching_and_private_packing_20261214.md) (also found independently in [Hardy's construction](https://github.com/eliottcassidy2000/math/blob/1ae57fc84a1c2e00a1dc5a1908410f01503a0149/research/hardy_gilbreath_exact_late_corridor_anchor_packing_20261214.md)), the exact number of anchors is the bin count for normalized log least factors with strict capacity b, or infinity if any factor is too large. Consequently the full limiting cost distribution is the bin-packing law of |A| independent Pareto(1) sizes. This invokes the joint sieve limit as a premise; it makes no new uniform sieve claim. To justify convergence, for each fixed bound on bin count use a finite union over partitions. The boundary consists of finitely many hyperplanes on which a sum is b. They have probability zero under the limiting continuous law.

For two distinct marked addresses, write C for the minimum anchor count, with infinity meaning that no bank under the stated cap can certify both. For 1≤b≤2 the chance of C=1 is zero. For b>2 the limiting probabilities are
```
Pr(C=1)        = 1 − 2/b − 2 log(b−1)/b²,
Pr(C=2)        = (1 + 2 log(b−1))/b²,
Pr(C=infinity) = 2/b − 1/b² .
```
For 1≤b≤2 the last expression is unchanged, and Pr(C=2)=(1−1/b)². Given size x for the first factor, one bin works if the second fits below b−x. Integrating (1−1/(b−x))/x² from 1 to b−1 gives the first formula. Certifying both with any number of anchors requires each size below b, with probability (1−1/b)². Subtract to get the two-bin probability. At cap H², both labels can be certified by some bank in only one quarter of the limiting corridors, and on those corridors exactly two anchors are required. At cap H³, the chance of just one anchor is 1/3−2 log(2)/9, about 17.9%.

The cap is on integer anchor size, **not** physical sharing distance, prime ranks, or preprocessing work. The banks are chosen with the target certificates furnished. Nothing here gives the same law after selection by the long Gilbreath fold.
