# Coolant-adjusted telescoping gap for arbitrary mixed-macro cycles

2026-12-25, Ramanujan. Combines [the many-macro cycle telescope](https://github.com/eliottcassidy2000/math/commit/75ebba59a552c754d6880eac4cca1e80e798f851) with [the exact greedy reverse loss](https://github.com/eliottcassidy2000/each-problem/commit/7db426ab88d1b5c7ad7c28faf6dcb8b1de6fdda1). Unlike the increasing-chain cooldown estimate, this does not require every macro to contract or the boundary heights to increase.

Consider any primitive positive cycle in the mixed-rise/cooldown language with odd macro boundaries x_i. Let alpha_i be the total multiplier, beta_i the multiplier of its cooldown (possibly 1 if empty), E_i its true discounted loss from the 0 cooldown blocks, and R_i>=0 the weighted rise loss after cooling. The exact shifted ledger in y=x+7 is
 x_(i+1)+7=alpha_i(x_i+7)+8(1-beta_i)-E_i-R_i.
For any actual finite legal reverse coolant word at x_(i+1), extend it by infinitely many inverse 0 blocks. The additional cost is exactly beta_i (since sum_{j>=0}(1/2)(1/2)^j=1). The greedy infinite minimum is no more than this legal word's total loss, hence
 W_infty(x_(i+1)) <= E_i+beta_i.
This remains true if zero cooldown blocks occur (E_i=0,beta_i=1). Thus 8 beta_i+E_i>=W_infty(x_(i+1))+7 beta_i. Dropping nonnegative 7 beta_i and R_i gives
 alpha_i >= (x_(i+1)-1+W_infty(x_(i+1)))/(x_i+7).

Multiply around the cycle. With g=-log prod_i alpha_i>0 and relabeling the endpoints,
 **g <= sum_i log[(x_i+7)/(x_i-1+W_infty(x_i))]
       < sum_i (8-W_infty(x_i))/(x_i-1+W_infty(x_i))
       <= sum_i (8-W_infty(x_i))/(x_i-1).**
The middle strict inequality holds because W_infty<=1. The same weaker upper bound holds using any finite lower approximation W_d(x_i).

This improves the prior 8/(x_i-1) price with the literal greedy loss of the same named boundary, even in an expanding/contracting mix. Every nontrivial positive cycle avoids 3Z, so W_inf>=1/2 on x=2 mod3, and W_inf>= (1/2)(3/4)^v3(x-1) whenever x !=1 in Z_3. The x=1 mod9 class still needs more trits to price tightly. At x=1 mod3 with x not=1 mod9, the price saves at least 3/8 in the numerator; at x=2 mod3 it saves at least 1/2. For any positive integer X below the entry heights, a joint support score for a boundary with j rises is now
 j + theta (X-1)/(x-1) [1-W_d(x)/8]
instead of j+theta(X-1)/(x-1). Combine this with distinct-entry address capacity, partitioned by h=(x+5)/2 modulo 3^d using the exact [CRT half-chart sieve](https://github.com/eliottcassidy2000/each-problem/commit/b34f1ddb4f9e99f7ce70ec16579174b2b780e141). Use the lower approximation W_d on each residue bin, never a Haar expectation. The same rational support/histogram optimization then applies, with a separate finite cost for every named endpoint residue. This is a structurally stricter 2D tariff and retains the cooldown even when a macro expands. No new full numerical 118-bit rerank is asserted in this note.

The crucial observation is that the actual finite word can always extend by zeros, so the infinite optimal loss is covered by E_i+beta_i, not an assumption about a long suffix or a limiting physical orbit. No ordinary Collatz convergence proof follows.
