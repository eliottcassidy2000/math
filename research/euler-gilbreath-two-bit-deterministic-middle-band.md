# Exact deterministic two-shared-bit optimum on a discount interval

For binary stride one with two shared bits (triples as edges), start at 00 or 01, or their complements. For every 1/2≤q≤13/20, the minimum deterministic TV from uniform triples is exactly

    5/8−q³.

This contrasts with the [distinct discounted mixture optima for the two entrances](https://github.com/eliottcassidy2000/abstract-structures/blob/58046c75b1205a5f9cd3351e1a3f49d8449cf6e6/abstract-concepts/shannon-gilbreath-two-shared-bits-exact-discounted-curve.md). At q=1/2, for example, the deterministic optimum is 1/2 at both entrances, whereas the mixture values are 5/16 and 1/4 respectively.

The time-zero, time-one and time-two edges of any walk form a set of at most three triples. Its occupation mass is at least 1−q³ and its uniform mass is at most 3/8, yielding the lower bound without any relaxation.

For 01 use the legal walk

    011, 110, 101, 010, 100, 000, 000, … .

For 00 use

    001, 010, 101, 011, 110, 100, 000, 000, … .

In each walk the first three distinct edges have masses (1−q), (1−q)q, (1−q)q², each at least 1/8 throughout the stated interval. The last of these masses is increasing from 1/8 up to q=2/3. All other non-loop edges are each used once at time at least three; their masses are bounded above by (1−q)q³≤(7/20)(13/20)³<1/8, since that function increases up to 3/4. The terminal loop mass is at most q⁵≤(13/20)^5<1/8. Thus all the positive excess over the uniform triple law is on the first three edges, giving exactly 5/8−q³.

This strengthens [the early-edge obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-exception-discounted-flow-deterministic.md) to exact deterministic attainment on an interval. It makes no claim that a prime tape realizes these binary walks.
