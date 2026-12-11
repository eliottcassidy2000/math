# The homogeneous trit two-cycle has an exact four-layer basin

This concerns the cyclic **trit transfer derived from Rule 30**, not the center column or the finite-seed cellular automaton. The [all-depth Fibonacci bound](https://github.com/eliottcassidy2000/math/commit/9598d9ca0a01aea68e67913bc51769e47ced1461) supplies a homogeneous lower bound; the full backward tree of the homogeneous two-cycle can be described exactly. Use the [local predecessor constraints](https://github.com/eliottcassidy2000/math/blob/c060cfc8196648fcd988cced67f8bad47c799de3/05-knowledge/results/hardy_rule30_trit_defect_blocks_cross_depth_20261211.md).

Let L_n=F_(n−1)+F_(n+1) count independent sets on the cyclic n positions, with the width-one loop convention. Let W_1 and W_2 be the eventual fiber sizes whose outputs at even time are 1^n and 2^n, respectively. **For every n≥1,**
```
W_1 = L_n + 4 [4 divides n]
W_2 = 1 + 2^(1+n/2) [2 divides n] + 4 [4 divides n]
```
Here the middle term is included only when n is even. The only transient heights in this basin are 1 through 4. At any depth s, truncate the table below at height s and add the cycle vertex itself to each phase. At odd time the phase labels swap.

```
height  first reached   number                 even-time phase
  1        2^n          L_n−1                       1^n
  2        2^n          2^(1+n/2), if 2|n           2^n
  3        2^n          4, if 4|n                   1^n
  4        2^n          4, if 4|n                   2^n
```

## Proof

If t_i is the input trit, write b_i=[t_i=2] and a_i=[t_i≠0]. The output at i is 2 when a_i XOR b_(i+1)=1, otherwise b_i. Thus output 0 forces b_i=0, output 1 forces b_i=b_(i+1)=1, and output 2 forbids b_i=b_(i+1)=1. These are sufficient: recover a_i from the displayed xor and the output, and b_i≤a_i is exactly the three conditions. An output word therefore has a predecessor precisely when it avoids cyclic 10 and 121. Necessity follows directly. For sufficiency, set b_i=1 exactly at each 1 and at the site immediately following a 1. The only possible conflicts would be a forced 1 at a 0 (10), or two forced consecutive bits starting at a 2 (121).

The target 1^n has the sole predecessor 2^n. For 2^n, choose any cyclic independent set of positions with b_i=1. Each selected site gives an input 02 domino ending there, and uncovered positions are all 1. This accounts for L_n choices, including 1^n. A cyclic mix of 1 and at least one domino contains 10 and cannot have any predecessor. The only extending off-cycle words are the two alternating 02 words, possible exactly for even n.

For each alternating 02 target, each 02 cell pair has preimage block 01 or 12, independently. Two adjacent 01 blocks give 10, and two adjacent 12 blocks give 121. Alternating the two kinds gives neither pattern. Thus onward branches exist only if 4 divides n, and their extendible words are the four rotations of repeated 0112. Each has one predecessor, the corresponding rotation of repeated 1222. Each of those has one predecessor, repeated 2210 in the same rotation. The forced bits follow directly from the local relations. That last word contains 10 and is a leaf. This proves the full table and the formula, including exact saturation by depth four (earlier for n not divisible by four).

In particular the stronger of the two homogeneous phases is capped by L_n+4 for every n≥5, even at unbounded depth (widths two and four have the explicitly listed larger 2-phase).

## Exact separate census of *global* eventual maxima

Exhaustive functional-graph peeling at widths 1 through 14 confirms the formulas and gives these labeled eventual global maxima. The nonhomogeneous maximum beats both homogeneous phases at **every width from 6 through 14**. Listed depth is the largest time to reach any cycle, not the saturation time of the homogeneous cycle.

```
n   max depth  global max   1-phase  2-phase
1         0          1          1        1
2         2          5          3        5
3         1          4          4        1
4         4         13         11       13
5         6         11         11        1
6        11         20         18       17
7        21         43         29        1
8        33        261         51       37
9        45        210         76        1
10       45        217        123       65
11       75        617        199        1
12       98       1192        326      133
13      154       2937        521        1
14      157       3350        843      257
```

The census builds the forward map on all 3^n words. Remove indegree-zero vertices, then process them in reverse order. Each cycle vertex is its own phase at time zero. A removed vertex has the phase immediately before the phase of its successor, on that successor's cycle. Summing all vertices by phase gives the eventual exact fibers up to the output's rotation along each time cycle; the global maximum is independent of time once the whole graph lies on cycles. For example at width 14, one maximizing phase at time zero is 00200202102202 in a time cycle of length 728. This is evidence at finite widths, not an asymptotic claim on global fibers.
