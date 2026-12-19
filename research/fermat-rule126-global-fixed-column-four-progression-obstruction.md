# No four equally spaced live times in any fixed Rule 126 column, even across resets

For the public single-cell Rule 126 orbit, fix any column x, positive or negative. Its entire time support contains no nonconstant four-term arithmetic progression. The [within-panel obstruction](https://github.com/eliottcassidy2000/math/blob/4105b4151b92a8c307c43a39257c614f55ca7178/research/cauchy-rule126-four-term-progressions-forbidden.md) alone does not exclude progressions joined across resets. Here is the additional argument. As a sharp companion, a cross-reset three-term progression can occur only with its last two times in a block of length L≤2|x|, and its first time in the immediately preceding block. Equality occurs for every positive power-of-two |x|.

By reflection take x≥0. For a live time t≥1, put L=2^floor(log₂t) and d=2L−1−t. The [domino decomposition](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87807706725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md) gives d∈D_x, where D_x is the finite set of offsets d≤x with d & floor((x−d)/2)=0 from the [fixed-column formula](https://github.com/eliottcassidy2000/math/blob/d95f903cfe5f70395b598437d860a3cc3837baaf/research/hardy-rule126-stern-hyperbinary-fixed-column-counts.md). For clarity, this necessity holds even in a short block L≤x: the right lobe uses its Pascal index floor((x−d)/2) and row L−1−d, so any live index is disjoint from d. At the reset d=0 the full interval also obeys the predicate. As before, t≥x by finite propagation.

## A three-term progression cannot end with two different blocks

Suppose t₀<t₁<t₂ are equally spaced and live. If t₂ lies in a block later than that of t₁, their endpoint sizes satisfy L₂≥2L₁. Thus
```
t₀=2t₁−t₂=4L₁−2L₂−1−2d₁+d₂ ≤ d₂−1 ≤ x−1,
```
a contradiction. In the same final block L, a first time before it has 2d₁−d₂≥L, so x≥L/2. Then t₀≥x≥L/2 puts it in the immediately preceding block. For any x=L/2 a power of two, the live example is (L−1,3L/2−1,2L−1): two full reset rows and the live edge of the right lobe at offset x. This proves sharpness of the cutoff.

## The seam cannot supply a fourth term

For four equally spaced live times, applying the three-term observation twice puts t₁,t₂,t₃ in the same final block L. If t₀ is also there, all four offsets are in D_x, which cannot contain an arithmetic progression of length four by the Gray conflict rule below. Otherwise t₀ lies in the immediately preceding block, with its own offset e=L−1−t₀<L/2. Its offset in the extended coordinate of the final block is e+L. These four extended offsets, e+L,d₁,d₂,d₃, are equally spaced.

The [Gray incidence condition](https://github.com/eliottcassidy2000/abstract-structures/blob/603a717653fda3b7094240b412af54d52f682d7d/abstract-concepts/rule126-joint-live-columns-gray-incidence.md) says that offsets in D_x can never disagree at bit j+1 when they both have bit j set. The only change from e to e+L is setting bit m where L=2^m. At bit m−1 this cannot produce a conflict: e has bit m−1 zero. At bit m it cannot either: every other offset is <L, so no other offset claims that bit. No other conflict can change. Thus the extended four offsets are pairwise compatible.

But in any four equally spaced integers of positive lag h, let k=v₂(h). Either the first and third or second and fourth have bit k set in both. Their difference 2h flips bit k+1. This is exactly a forbidden Gray pair. The contradiction also proves the same-block step. For x=0 the support is the powers-of-two reset times, including t=0, and the three-term argument excludes any triple (each block contains just one point). For x>0 time zero is dark.

## Check and scope

Direct simulation through 2,047 rows and columns 0,…,256 checked the offset description against every sampled cell. Pairing each pair of live times and looking for an equally spaced third or fourth found 8,731 cross-reset triples and no four-term continuation. This proves a global time-pattern exclusion in the Rule 126 comparison only. The Rule 30 fixed-seed orbit has no corresponding known reset, and ordinary prime-gap parity can already realize four contacts inside one dyadic panel; neither problem follows.
