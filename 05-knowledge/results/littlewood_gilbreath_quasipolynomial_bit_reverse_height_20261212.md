# Quasipolynomial integer height for the strict bit-reversed switch chamber

[Riemann's compact growing-delay construction](https://github.com/eliottcassidy2000/math/commit/eaae00aebb079f8b3307278e263a1bde62b79a89) starts from bit-reversed powers with exponentially large gaps in depth. The comparison chamber itself needs much less: replace them by

    G_M(i) = 2^(sum over b=0,...,M-1 of (M-b) bit_b(i))

on the 2^M ambient sites. All comparison signs are identical to the bit-reversal signs, but the maximum entry is exactly 2^(M(M+1)/2). Consequently the same guarded one-mark switch at Mersenne depth d has a positive integer witness of height **exp(O((log d)^2))** before arithmetic scaling. The chamber and its site-form rank are unchanged. This does not itself remove the separate small-prime preclearing cost from the packing theorem.

## A directed-ratio invariant

Start at A_1=(1). From a length-L tape A_L construct A_(2L) by interleaving the original tape and its copy multiplied by c=2L, with the scaled value at the odd index. Let R_L be the maximum of 1 and every adjacent **right-to-left ratio**, meaning next value divided by current value, across all rows of the difference triangle of A_L. All those row entries are positive. I claim R_L<=L.

Suppose a row of A_L is a=(a_0,a_1,...). Its lifted even-depth row interleaves a_i,c a_i. Because c>R_L, the odd member is greater than either incident even member; the next row interleaves (c-1)a_i and c a_i-a_(i+1), with the natural last endpoint. A further difference interleaves D(a)_i and c D(a)_i. This proves the even-depth form by induction and recovers the exact strict bit-reversal signs at every layer. It also explains why the dangerous comparison needs only one directed ratio, not the full ratio between the largest and smallest entries.

On an even row the forward ratios are c or at most R_L/c. On an odd row the two kinds of ratio are bounded by

    c/(c-1)  and  (c-1) R_L/(c-R_L).

Both are <=c when c=2L and R_L<=L, proving R_(2L)<=2L. Multiplying c=2,4,...,2^M along the branch of all one-bits gives the claimed height. For context, within the same nested construction with integer scale multipliers, quasipolynomial growth is inherent: for R>=2 any admissible factor c>R gives next directed maximum at least max(c,(c-1)R/(c-R)); minimizing this lower bound yields R+sqrt(R(R-1)) >= (1+1/sqrt(2))R. The odd-ratio bound is attained for an adjacent pair of ratio R in the smaller tape, and each later multiplier is larger than the preceding R. Thus the sum of their logarithms is quadratic in the logarithm of the width. This lower claim is only for nested multiplicative interleaving, not for every positive witness of the same signs.

## The switch and exact checks

Take L a power of two, d=L-1, and restrict G_M on 4L ambient sites to addresses 2,...,2L+1, as in Riemann's construction. Replace the first gap by the sum of the first d left-edge references of the unchanged suffix, and the last gap by the corresponding right-edge sum of the unchanged prefix. These changes are exactly the same endpoint folds as in that construction: the signed variation of the central gap pair is unchanged in the interior, and the two boundary comparisons reach zero precisely at the final midpoint read. Multiply by 8 and perturb the central gaps by plus/minus (1,-1). The earlier integer signs stay strict, and the first equality is at depth d.

Every edge reference is bounded by the maximum original entry, since ordinary absolute differences of nonnegative numbers do not increase that maximum. The two replacements therefore cost at most a factor d, and the raw words still have max gap exp(O((log d)^2)). Exact BigInt checks at depths 15,31,63,127,255,511 give maximum-gap bit lengths 26,34,43,53,64,76 respectively, and verify strict common prehistory and exact erasure depth for both tapes. At depth 511 this replaces a 2,000-bit-scale template by a 76-bit tape, before enforcing residue admissibility.

The powers of two here encode the ordered binary hierarchy, but their weights grow only linearly by bit significance. This makes a distinction between height needed to realize the integer comparison matrix and height added by fitting that matrix into an arithmetic wheel.
