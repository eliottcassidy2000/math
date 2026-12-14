# Pair-pooled 59-label codes are optimal at every distance

[Neményi's finite table](https://github.com/eliottcassidy2000/math/blob/58b8099b40b310727bf5a337518c4ebd160276d9/research/gilbreath_homogeneous_59_universal_three_optimal_two_through_26_20261214.md) has a repeatable block that closes **all distances**, not only d≤26. On the same 18 homogeneous shapes, allow repeated returned frames (each returning at most two named Rule 90 cells XORed). Let n(d) be the least frame count for Hamming distance at least d. Then
```
n(1),n(2),n(3),n(4) = 5,6,8,9;
n(d) = ceil(17d/9)                      for even d≥6,
n(d) = ceil(17(d+1)/9)−1                for odd d≥5.
```
The lower bounds hold for arbitrary binary encodings, not only pair pooling. For a channel with f wrong frames and e marked erasures use d=2f+e+1. Erasure compaction and raw-tap faults are not covered.

**Lower bounds.** With 18 codewords, a binary coordinate splits at most 9·9=81 of the 153 unordered pairs. Hence n≥ceil(17d/9). When d is odd, appending one overall parity bit raises all odd pair distances by one and retains the even distances; the extended code has minimum at least d+1. Apply the previous bound and subtract one. The four short exceptions use injectivity, puncturing, and the finite Hamming bounds as in the source (for d=4, puncture one coordinate and use d=3).

**Matching construction for arbitrary d.** The source's distance-18 code uses 34 returned frames. It attains the pair-count lower bound with equality, so every pair of shapes has distance exactly 18 and each of its columns has nine zeros and nine ones. It is therefore an equidistant block, not just a lower-bound witness. The source also gives exact anchors at each of d_0=5,…,22, one in every residue class mod 18. For any d≥5 choose the unique d_0 in that range with d≡d_0 mod 18 and write d=d_0+18t. Return the source's optimal d_0 code followed by t copies of the equidistant block; each pair distance grows by exactly 18t and the length by 34t. Both lower-bound expressions grow by 34 under d↦d+18. This proves equality at every step. The original finite [physical-tap replay](https://github.com/eliottcassidy2000/math/blob/7c5b474f9beac384b3476c061186cee39e3d5e16/research/replay_gilbreath_homogeneous_59_universal_three_optimal_two_20261214.js) certifies all anchors and all 34 columns; repeating them does not increase per-frame arity.

This gives an ultimately affine period-18 law for optimal returned length. It does not assert optimal total source-wire appearances, or work if each frame is required to be a different query. The result concerns the finite homogeneous shape bank, not the prime wall.
