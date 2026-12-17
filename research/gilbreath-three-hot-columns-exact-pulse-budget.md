# Three hot columns have exact base pulse budget 2H−1

This settles the three-column case left open by the [two-column and binary-prefix pulse budgets](https://github.com/eliottcassidy2000/math/blob/d58ee13d446fcc5dc69a997fa506347ce04f5831/research/hardy-gilbreath-sharp-two-column-and-binary-prefix-pulse-budgets.md). For binary driving b_i, use the sequential absolute differences

    u_i=|u_(i−1)−b_i|, v_i=|v_(i−1)−u_i|, w_i=|w_(i−1)−v_i|.

If all three initial heights are in [0,H], for integer H≥2, then **2H−1 base-drive ones suffice and are necessary** in the worst case. The positions of the zeros are unrestricted.

## A last reflection reduces the third carry to a two-bit boundary charge

Fix a time T at which a carry is still hot. The first two cannot be hot after 2H−2 base ones by the cited two-column bound, so it suffices to bound the number P_T of base ones when w_T≥2. Let r be the last positive time when v_r>w_(r−1), or let r=0 if this never occurs. After r the last carry only subtracts, so

    Σ_(i=r+1)^T v_i = w_r−w_T ≤ w_r−2.

For r>0 we have w_r≤v_r. The modulo-two linearization of absolute differences gives b_i≡v_i+v_(i−2) mod 2, with virtual initial bit v_(-1)≡v₀+u₀ mod 2. Consequently, writing e_r=(v_r mod 2)+(v_(r−1) mod 2), any suffix from r has

    P_T−P_r ≤ 2 Σ_(i=r+1)^T (v_i mod 2) + e_r.

Thus r=0 gives P_T≤2(H−2)+2=2H−2 immediately. For r>0 the suffix is bounded by 2v_r−4+e_r. It remains to bound the pulse count already spent when the last reflection occurs.

## Charge the prefix

First suppose u₀=U≥2 and r is at or before the first seam s with u_s=1 (or s never occurs). Then P_r=U−u_r. As in the [adjacent-carry interval proof](https://github.com/eliottcassidy2000/math/blob/09e4cae3c19c27232ad2e83effa2803e9c44363f/research/gilbreath-adjacent-hot-carries-exact-reset-budget.md), once v enters [0,u] it stays there up to the seam. If v_r≤u_r, then P_r+2v_r≤U+u_r≤2H. Otherwise v has only subtracted until r, so v_r≤H−Σ_(i=1)^r u_i≤H−P_r, again giving P_r+2v_r≤2H. Both yield P_T≤2H−2.

If u₀≥2 and r is strictly after the seam, v_r≥2 implies v stayed hot throughout the binary-u portion. Therefore v_r=v_s−Σ_(i=s+1)^r u_i. On that portion the base drive is the bit-flip tape of u, so it has at most twice the number of ones in u plus one initial boundary flip. The adjacent-carry bound gives v_s≤H−binom(U,2) because v_s is hot. Hence

    P_r+2v_r ≤ (U−1) + 2v_s + 1 ≤ 2H.

The same suffix bound applies.

Finally suppose u₀ is binary. Since v_r is hot, it has always been hot and only subtracted, and the bit-flip count gives P_r+2v_r≤2H+1. If e_r≤1 this is enough. If e_r=2, then both v_r and v_(r−1) are odd, so v_r≥3. If r=T the prefix bound alone gives P_T≤2H−5. Otherwise v_(r+1)≥v_r−1≥2 because u is binary. In the suffix estimate we can save at least two by using v_(r+1) mod 2 instead of v_(r+1). This offsets the extra boundary charge and again yields P_T≤2H−2.

For sharpness, use the cited construction with two initially binary predecessors and a height-H third. The first two remain binary and supply exactly H−2 pulses to the third while the original drive contains 2H−2 ones. The last carry is still 2, establishing necessity even in this restricted class. An exhaustive finite-state replay over all initial states and all intervening zeros independently gave 2H−1 for every H=2,…,35. The proof, not that replay, covers all H. No claim is made about where such binary forcing arises on prime collars.
