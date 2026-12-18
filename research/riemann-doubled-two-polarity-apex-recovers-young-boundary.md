# Recover a whole Young boundary from two ordinary Hamilton counts at fixed replication two

Use the [one-apex boundary tournament](https://github.com/eliottcassidy2000/math/blob/07a94f16bcc4b5ca405c321ffc8776816bab2be3/research/chorded-gauss-cap-one-apex-hamilton-and-long-collatz-joins.md). For a binary word w of fixed length n, double each chain letter, and take two ordinary (unmarked) Hamilton-path counts: one with w and one with its bitwise complement. **The ordered pair identifies w up to reversing and complementing simultaneously.** No replication growth with n is required. Without doubling this fails already for same-shape words of length seven. This is an observer theorem, not a prescribed-Hamilton-number construction.

## The two ordinary reads

Let c_d(w) count 10 pairs at distance d in w, and set F_w(z)=Σ_(d≥1) c_d(w) z^(d−1). Replicating each letter t times gives, at b=2^t,
`H_b(w)=1+c_1(w)+(b−1)^2 F_w(b)`.
Indeed each inversion pair of original letters contributes (b−1)² times b to the appropriate gap power, and the number of sentinel 01 rises is 1+c₁(w). The complementary board gives the 01 gap profile on the original word.

Write F_minus=F_w−F_complement and F_plus=F_w+F_complement. The coefficient of z^(d−1) in F_minus is the sum of the first d letters minus the sum of the last d. In particular its constant is in {−1,0,1}. Equality of both Hamilton readings at b=4 first forces equality of this constant (reduce the difference of the two counts modulo 9), and then equality of F_minus(4). Multiplying F_minus by 1−z gives the mirror differences as signed digits in {−1,0,1}. Base four is injective on these signed words: for two such digit strings the largest differing digit strictly dominates the whole tail (whose differences are at most 2). Thus the mirror differences agree coefficientwise.

## Why the remaining carries cannot hide a second word

For candidate words w,v let U,V be their signed polynomials, with coefficients 2w_i−1 and 2v_i−1. The star operation reverses the coefficient order in length n. We just proved U−U*=V−V*. Put
`B=(U−V)/2, C=(U+U*+V+V*)/4`.
These are symmetric length-n polynomials with coefficients in {−1,0,1}: on a mirror pair the two words either agree and contribute to C (if the pair is equal), or change both signs and contribute to B. Their supports are disjoint. The autocorrelation difference is UU*−VV*=4BC. If B=0 the words agree. If C=0 they differ only by reverse-complement.

Assume both factors are nonzero and strip the initial zero powers of z from each. Their product P is palindromic of degree 2m with m≥1. Its central coefficient p_m is zero because both original words have autocorrelation n at lag zero. Its high-half polynomial is Q(z)=Σ_(i=1..m) p_(m+i) z^(i−1). The coefficient at lag i in the difference of F_plus is −2 p_(m+i), because 10 plus 01 counts equal half of n−i minus the signed autocorrelation. Equality of the count sums therefore requires `9Q(4)+p_(m+1)=0`.

For m=1, Q=p₂≠0 and this equation is impossible. For m≥2 the normalized absolute value |P(4)|/4^(2m) is at least (1−Σ_(j≥1)4^(−j))²=4/9, by dominating the tail in each factor separately. The coefficient at lag j below the leading term has magnitude ≤j+1 by convolution. But the displayed count equation bounds the contribution of the high half by (m·4^{1−m}/9≤1/18); the low half contributes at most Σ_(j≥3)(j+1)4^(−j)=13/144, and the center contributes zero. The sum 7/48 is below 4/9, a contradiction. This argument accounts for all carries without separating the digits of either count.

## Sharp example and one-read obstruction

The trimmed words 1010100 and 1100010 both have three ones and four zeros, and both give (73,9) with t=1. With t=2 the ordered pairs are (12451,165) and (12477,191). Reverse-complement preserves both counts exactly by reflecting each inversion, so the residual ambiguity is genuine. One named bit where the two candidates differ resolves it (or known unequal row/column counts).

One polarity at *all* replication scales can fail even with the same rectangular shape: 100111101010000 and 101011110000100 have identical 10 gap counts `[4,3,4,4,3,4,4,4,4,2,2,1,1,1]` and hence identical H_b at every b. Their complementary H₂ totals are 535 and 1375. This separates the aperture in the single count from the two-polarity read. It complements the [marked/unmarked cap distinction](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md), without claiming a new Chan–Pak spectrum realization.
