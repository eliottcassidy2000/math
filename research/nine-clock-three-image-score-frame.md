# Three image banks and one parity bit recover the collision score exactly

Inputs: [universal three-symbol nine-clock returns](nine-clock-universal-partner-pooling.md), [round-robin summaries](https://github.com/eliottcassidy2000/abstract-structures/blob/6b2c610ab8238bc94ec45aaaa910f12b57972f06/marked-matching-walk/pair-pool-overlap-and-round-robin-score-recovery.md), [unequal rotating bin budgets](https://github.com/eliottcassidy2000/math/blob/ca30a31a34689137ba8da35c3f58964d22c02c06/research/reconnection-rotating-pools-overlap-score-and-nested-budget.md), [binary circuit invisible to pairs](https://github.com/eliottcassidy2000/math/blob/a3f86c5b54e5fcc719b5e3ac84372fa840a7b65e/research/reconnection-rotating-binary-circuit-exact-tv.md).

For two named clean matchings X,Y in S3, put I_i=1_{X(i)=Y(i)} and P=1_{sgn X=sgn Y}. Identity, transposition and 3-cycle are the only relative types. Their pairs (I_0+I_1+I_2,P) are (3,1),(1,0),(0,1). Hence pointwise, before any distributional limit,
```
6 1_{X=Y} - 1 = (2/3) sum_i (3 I_i - 1) + (2 P - 1).
```
It holds as well for the three preimage banks. Summing over pairs of positions reconstructs the uniform-label collision score from **four pooled summaries**, not the raw word. The three image banks are individually lossless for the previous single-return TV and barely overlap each other for a rotated pair; jointly their simultaneous score summaries give a tight frame on the four-dimensional part perpendicular to both the constant and the sign. The parity read is blind to the single-return TV but supplies the missing fifth centered score direction. This is an exact distinction between preservation on alternating reads and recovery from simultaneous summaries.

## Sharp linear two-bank cost after paying for parity

Under independent uniform labels, use the covariance inner product between centered collision kernels, which equals trace of the product of their centered bin projections. Each ternary bank has squared norm 2 and inner product 2 with the full kernel (squared norm 5). The parity kernel has squared norm 1 and is orthogonal to every one of the six ternary kernels, since each bin pairs opposite parities.

The Gram of two different ternary banks has diagonal 2 and off-diagonal g: g=1/2 for two images or two preimages; g=1 for one of each. The projection of the full kernel onto their span has squared norm 8/(2+g). Adding parity therefore recovers the fractions 21/25 and 11/15 respectively. These are exact best linear fractions, also for full-word collision scores since distinct-position centered terms are orthogonal. For two image banks the **two raw read labels** nevertheless recover each permutation completely. With an image and a preimage there is one double bin and four singletons, giving raw two-label score fraction 4/5 rather than 11/15. No implication for arbitrary higher-order interactions: the cited XOR-circuit constructions can hide a contrast from every pair.

## Another distinction: score summaries are not word sketches

With a common input word, the formula uses counter summaries from all three coordinate banks and parity. With just one bank selected per position, one cannot compute the same linear combination of pair kernels. If the read is adaptive and already knows X, a direct bit 'equals X' recognizes that pair's full collision. Neither fact rescues a single unmarked fixed binary bank, which cannot implement the marked equality condition for every X. The same division appears in the exact marked-vs-universal nine-clock TV budget.
