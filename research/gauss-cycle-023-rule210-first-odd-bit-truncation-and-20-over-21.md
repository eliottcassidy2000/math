# Rule210 canonical seed is literal first-parity-defect truncation

Cycle 38/223, 000023 (encryption topic excluded). Resolves the no-support-growth theorem and fiber counts from [canonical seed pass](https://github.com/eliottcassidy2000/math/commit/99ceb3fd2113e4e25dcbc78f73f747a8fd3186d9), and sharpens the right-tail dynamics.

Use the right-moving pair tail, e_i,o_i in F2, update
 e_i'=e_i+(1+o_i)e_(i+1),
 o_i'=o_i+(1+e_(i+1))o_(i+1).
For Delta=time forward difference in F2, the exact all-order identities are
 Delta^r e_i = e_(i+r) * product_(a=0..r-1)(1+o_(i+a)),
 Delta^r o_i = o_(i+r) * product_(a=1..r)(1+e_(i+a)).
All quantities on right are at the original time.

Proof for e: put k=i+r, W=product(1+o_a) over i<=a<k. We claim W' e_k'=W e_k'. If W=1 but W'=0, the only possible new odd one inside that old all-zero interval is at its last index, requiring e_k=0,o_k=1, so e_k'=0. If W=0 but W'=1, pick any old odd one; for it to turn zero, the next odd bit must be 1 and its even bit 0, and this propagates through the interval to e_k=0,o_k=1, again e_k'=0. If W and W' agree there is nothing to prove. Thus Delta(W e_k)=W Delta e_k=W(1+o_k)e_(k+1). This proves induction. The o identity is analogous: gate V=product(1+e_a) over i+1<=a<=k. If V changes, propagating the corresponding e-flips forces e_(k+1)=1,o_k=0, hence o_k'=0. So V'o_k'=Vo_k', and Delta(V o_k)=V(1+e_(k+1))o_(k+1).

## Closed-form complete right tail
Newton's difference expansion at t=0 gives every e_i(t), o_i(t) as the binomial sums with these coefficients computed directly from the initial suffix. There is no nonlinear simulation required. If the tail has m pairs, every degree <=m-1, and period divides nextpow2(m) from time zero, sharp (all odd bits zero and last even bit1). The largest degree of any of the coordinate sums gives exact least period. This closes the empirical period and support rungs from previous pass.

## Canonical left-wedge seed
Alpha_r=Delta^r e_0(0) is simply the initial even bit at 2r, provided no earlier odd bit is 1. Once the first occupied odd position is reached, all later even bits vanish from the canonical seed (the even bit of the same pair as that first odd one is retained). Thus eta is exactly the original even-position prefix strictly BEFORE the first occupied odd position, or the entire seed if all occupied positions even. No support growth, proved all widths.

By the previous scattering theorem, Rule210 agrees with Rule90 of this eta on the ENTIRE left wedge x<=t. If eta is symmetric about its own midpoint, that single fixed column is eventually zero; otherwise no fixed column is eventually periodic. The nonlinear tail is not lost globally; it remains in the separate right-moving register and simply does not enter this wedge.

## Exact fibers and the 20/21 law
For m pairs with leftmost bit1, each canonical seed whose last 1 is at 2(r-1) (r<=m) has exactly
 F_(m,r)=(4^(m-r+1)+2)/3
 original normalized seeds. Before pair r-1 all odd marks must be zero and even marks fixed. First odd mark at r-1 gives 4^(m-r) free suffixes. If that odd mark is zero, beyond it all pairs must be zero until a first B=01 (whose later suffix is arbitrary), or all zero. This adds (4^(m-r)-1)/3+1. Thus previous aggregate counts are exactly the per-word counts.

Canonical words of length r number 2^(r-2) for r>=2, one at r1. The palindromic canonical words number 2^(ceil(r/2)-1) for every r>=1. Divide sum_r palindrome_count*F_(m,r) by number of normalized seeds 4^m/2. As m->infty, the exact probability of a seed with an eventually zero fixed column is
 (8/3) sum_(r>=1) 2^(ceil(r/2)-1)4^-r
 = (8/3)[(1/4)/(1-1/8)+(1/2)(1/8)/(1-1/8)]
 = 20/21.
Thus the complementary 1/21 has no periodic stationary column anywhere, despite universal zero density. The distribution of R itself tends to P(R=1)=2/3 and P(R=r)=2^(1-r)/3 for r>=2. This 20/21 is an exact finite-seed asymptotic, not a numerical association with aliquot 20.

Replay: all 4^m initial tails for m=1..8, at every r<m, tested both difference formulas by direct forward evolution and iterative XOR differences: 1,339,848 checks, all pass. The proof is all orders.

## Archive joins
- [Gilbreath marked first-exit bit](https://github.com/eliottcassidy2000/math/commit/f50d86df9c870a2c57381f5ee70ea9e21c2e929f): a first mark changes future allowable transport; in Rule210 the exact first odd mark closes a whole interior register.
- [MRB Newton sign chambers](https://github.com/eliottcassidy2000/math/commit/9d663c7239e0ce1505c595d7de0dff976a310a1e): Newton differences can carry shape data directly; ours vanish precisely after a named binary guard.
- [Golden product/Zeckendorf carries](https://github.com/eliottcassidy2000/math/commit/20663e2992b9aad6adcf28c05edf21565f149b39): canonical normalization keeps essential address choices while bundling the irrelevant remainder; here exact fiber costs follow.
- Peer tetrahedral sign geometry: a local relation in the lifted carrier is enough for global propagation, here the gated difference product is the crucial identity. No Rule30 theorem, encryption method or Collatz claim.
