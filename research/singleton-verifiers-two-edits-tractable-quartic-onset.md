# Two edits are tractable; the third makes exact-cost decisions hard

For a repeatable singleton multicover bank, let B(k) be the minimum reads for level k and E the set where B(k)=2k. Assume the supports include a shore Y and its complement; every other support occurs together with its complement, and at least one member of every pair differs from Y in at most r probe positions. Let P be the number of probes, and give the queried k in binary.

**The threshold is r=3.** At r≤2, membership in E is in P; at r=3 it is NP-complete even if the eventual period is one, by the [three-edit reduction](https://github.com/eliottcassidy2000/math/blob/68c48a641a8910d89c224801639f3839cf374eba/research/shared-seam-multicover-semigroups-and-period-one-hardness.md). At r=2 and period one the largest exact-cost onset has order Θ(P⁴). If the shore probes are additionally identified in pairs across the shore, the largest onset drops to Θ(P²).

## The two-edit quotient is a plate of equalities

At cost 2k every complementary pair splits k:k. In particular Y and its complement have weight k. Subtracting the Y equality from a row leaves at most two signed coordinates. A one-term equality sets that coordinate to zero; two terms of the same sign set both to zero by nonnegativity; two opposite terms identify the coordinates. Contract the equality graph and discard every component attached to a forced zero. For each surviving component i let (a_i,b_i) count its original vertices on Y and the opposite shore respectively. Then E consists exactly of k for which there are nonnegative integers t_i with

```
Σ a_i t_i = Σ b_i t_i = k.
```

The finite register (a_i,b_i) is the information that plain connectivity loses. A genuinely three-edit relation may instead be z=x+y, which is precisely the splitter used in the hardness compiler.

## Quadratic atoms and the polynomial-time binary query

Set d_i=a_i−b_i. Break any nonempty zero-sum multiset of d_i into minimal nonempty zero-sum pieces. A piece containing zero is a singleton. Otherwise let M and m be the largest available positive and absolute negative d_i. Order a minimal piece with an initial positive term and thereafter use a term of opposite sign to the current partial sum. Such a term is always available until the total is zero. The intermediate sums stay in [1−m,M]; the initial partial sum zero is counted once and the final zero is excluded. No two counted sums coincide, since the intervening terms would give a proper zero-sum submultiset. Thus the piece has length at most M+m≤P, the last inequality because the extreme differences come from distinct components and each is bounded by that component's size. This is the elementary partial-sum version of the [minimal zero-sum sequence bound](https://arxiv.org/abs/1401.0715). Every generator contributed by a piece is therefore at most P².

A boolean DP on two shore totals from 0 to P² computes all attainable diagonal values in that square; each step adds one available (a_i,b_i). Transitions strictly increase the sum of the totals, so they can be processed in increasing order. These diagonal levels generate E by the preceding argument. If they contain no positive entry, only k=0 is exact. Otherwise let a be the least positive diagonal level. In the residue graph mod a add one edge of weight e for each positive diagonal e, from each residue to the residue plus e. Compute shortest distances D_r from zero. Then a binary k is exact iff k≥D_(k mod a): shortest paths give the least representatives and a-copy additions give all higher ones. Unreachable residues remain unreachable. Graph/DP sizes and all non-query integers are polynomial in P. This algorithm decides exact cost, not the full off-face cost curve for arbitrary banks.

If the gcd is one, every residue is reached by a simple path of at most a−1 edges, each costing at most P². Hence the conductor is at most P⁴. A generator-count refinement follows by inserting B=P² in [Riemann’s residue-growth argument](https://github.com/eliottcassidy2000/math/blob/bcc58ef4a4ecf7424e56288d42631998f030482c/research/riemann-singleton-multicover-generator-onset-frontier.md): if e counts indispensable generators, then ce≤3P⁴. This does not claim sharpness along the whole tradeoff.

## Three equality components attain the quartic lower bound

Take a≥2 and b≥1, and prescribe the following component counts, on the two named shores:

```
(a,a−1), (1,b+1), (2,b+2).
```

Each component is realizable by cross-shore equalities on a bipartite spanning tree; a single swap of a shore probe for an opposite-shore probe imposes each equality, with the complementary support included. Thus the full bank has P=2a+2b+5 probes and only linearly many supports. The respective multiplicities t,u,v satisfy the balance t=b(u+v), so the common level is

```
k = (ab+1)u + (ab+2)v.
```

These are consecutive generators, so period is one and conductor is (ab+1)ab. To see this directly, put q=ab+1; residue j mod q has first representative j(q+1), because the number of q+1 summands is congruent to j and cannot be smaller than j. The last missing level is q(q−1)−1. Choosing a and b comparable proves Θ(P⁴), with leading lower coefficient 1/256 along a=b. Extra forced-zero probes pad to arbitrary larger P. The conductor formula was also checked against an exact enumeration in 600 parameter pairs; the largest conductor tested was 391,250.

If all P=2N probes are paired across the shore by explicit identifications, each surviving component is balanced, so E is generated by its component sizes in *pairs*, at most N. The same residue graph gives an O(P²) conductor. Two balanced components of n and n+1 pairs give Θ(P²) by the same consecutive-generator calculation. The extra quartic delay thus comes from preserving the two separate chamber counts, not from three-way constraints.

## Archive routes and scope

- [Marked root comparisons](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae): connectivity solves the equality part, while weights survive contraction.
- [Square-divisor orientations](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): as with labeled factors, a single total erases the orientation imbalance; the two counts are the useful data.
- [Gauge-invariant quartic trace](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde): using the common reference to cancel a row is exact; it does not reconstruct signed orientation data one never kept.

This is a repeatable singleton-bank result, not a cyclic-offset realization, a prime estimate, or a complexity-class separation.
