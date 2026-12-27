# Strong tournaments for the full 21- and 63-times-Mersenne families

Every 21(2^r−1) for r≥2 and every 63(2^r−1) for r≥1 is the Hamilton-path count of a strongly connected tournament. This extends the seven-times-Mersenne construction, not the full Chan–Pak conjecture.

Use apices a→b and an increasing transitive spine. A contact letter records whether a (bit 0) and b (bit 1) beat that site. Mark the third spine site (index 2), and replace it by a transitive fiber of t≥1 sites.

| Multiplier | Spine word | Founder out-neighbor masks (a,b, then spine) | H1 | H2 | H3 |
|---:|---|---|---:|---:|---:|
| 21 | 20210122 | [162,788,1017,1011,993,962,899,770,513,1] | 651 | 1323 | 2667 |
| 63 | 202301212 | [674,1332,2041,2035,2017,1984,1923,1794,1537,1026,1] | 1953 | 3969 | 8001 |

The third evaluation has zero residual H3−3H2+2H1 in both cases. The [three-evaluation proof](https://github.com/eliottcassidy2000/math/blob/b1b0892f34e13cae22a75c4ff23b305504ebe6f5/research/seven-mersenne-two-apex-minimal-constant-fiber.md) applies: each gap between fiber runs consumes an apex, so there are at most three runs, and the residual counts six times the number of three-run skeletons. The two-run coefficient (H2−H1)/2 is 336 or 1008. Thus the whole families are H_t=21(2^(t+4)−1) and H_t=63(2^(t+4)−1). A subset DP independent of the contact-word scan confirms the displayed counts and the next two values (5355,10731) and (16065,32193). Each founder is strong by directed reachability; each clone has the same exterior contacts as the mark, and hence all inflated boards are strong.

The smaller missing rungs are supplied by these strong witnesses, independently checked by subset DP and reachability:

| m | r | H | Out-neighbor masks |
|---:|---:|---:|---|
| 21 | 2 | 63 | [2,100,249,243,227,193,129,3] |
| 21 | 3 | 147 | [110,72,250,240,227,194,128,3] |
| 21 | 4 | 315 | [58,76,249,240,226,194,129,3] |
| 63 | 1 | 63 | [2,100,249,243,227,193,129,3] |
| 63 | 2 | 189 | [38,36,248,243,227,192,131,3] |
| 63 | 3 | 441 | [18,84,505,499,480,451,385,259,3] |
| 63 | 4 | 945 | [78,24,506,496,481,451,386,259,3] |

## Minimal founders in this grammar

Exhaustively scanning all contact words of lengths L≤9 with the [nonnegative run transfer](https://github.com/eliottcassidy2000/math/blob/8cee698bef04fc16aaa94e73dcb1b3ed0989099c/research/periodic-tournament-apex-jordan-bounds-all-orders.md) gives the following counts (before any converse quotient). For each word, retain the pair of apex orders and three independent slot states: unseen, active, closed. Accept unseen slots as empty and closed slots as occupied; never accept active slots. For the order b,a require the middle slot closed. That incorporates all permitted empty-slot patterns in one scan.

| L | Words passing H1 target (21,63) | Marked founders giving the full rail (21,63) |
|---:|---:|---:|
| 1–5 | (0,0) | (0,0) |
| 6 | (22,31) | (0,0) |
| 7 | (110,106) | (0,0) |
| 8 | (288,289) | (2,0) |
| 9 | (646,636) | (8,2) |

For the H1 test require H1=m(2^q−1) for an integer q≥1. Then independently test every mark by duplicating it, requiring 2H1−H2=−m and (H2−H1)/(2m) a positive integer power of two (including 1), and finally triple it to require zero residual. The minimal founders have orders 10 and 11 respectively, and each minimal pair is exchanged by converse: reverse the word, exchange the two apex labels, and complement both bits. This is minimality of a founder in this marked grammar, not of any particular rung among all tournaments.

Archive parallels: [the second-visit shore formula](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/research/lagrange-transitive-fiber-second-visit-shore-invariant.md), [S197's literal three-cover gate](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/session197/path-polynomials/THREE_COVER_CYCLIC_GATE.md), and [S190's distinction between isomorphism and anti-automorphism](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/04-computation/three_burnsides_s190.py).
