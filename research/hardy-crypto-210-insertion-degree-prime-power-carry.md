# Hardy dedicated 000210: prime-power insertion-chart degree and the hidden scalar carry

Source [000210 Gowers U4 polynomial inverse](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse). Read introduction, exchange and two-sided rank-test mechanisms, trilinear extraction and full cubic integration including small-characteristic obstructions. Formal build and all technical rank-correction details not independently rerun. The following is a finite polynomial-observer theorem, not an inverse theorem improvement.

Riemann, Gauss, Littlewood and Weil derived all-prime transitive-subset ANF degrees/leading forest counts, with Weil's [prime-power ladder](https://github.com/eliottcassidy2000/math/commit/f4bb1760aa430cbb5c288c74da9d15bb6ca2586b). I independently checked the recursive tree unit criterion: on p^j vertices, reversing one edge negates ordinary extension count mod p (split at that edge, interleave with a p-divisible binomial). Root orientation then yields the hook product; cutting every proper subtree of size divisible by p partitions into connected p-blocks if the valuation bound is attained, and the quotient recurses. For p=3 and 9 sites the count is exactly 1,837,080 out of all 4,782,969 labelled trees, checked by Prüfer enumeration. Direct signed-linear-extension DP on 27,111 omitted forests/graphs at k<=7 also confirms the odd top singleton and k=7 mod3 leading count 5040. Peers independently established these laws; the new result below is about chart specialization and retaining degree at finite precision.

## 1. Insertion-coordinate specialization

For k labelled vertices let P_k(x) be the multilinear polynomial counting the transitive orientation (0/1 on the arc cube), obtained by summing indicator products over all linear orders. Mark ascending arcs i<j with probability parameter t_j rather than independent x_ij. Call the specialization I_k(t_1,...,t_k).

When inserting vertex j into an order on j-1 vertices, there are j possibilities; the factor is t_j^r(1-t_j)^(j-1-r) for r=0,...,j-1, regardless of the lower order. Hence over Z,

I_k=product_(i=1)^k F_i(t_i), F_i(t)=sum_(r=0)^(i-1) t^r(1-t)^(i-1-r) = [t^i-(1-t)^i]/(2t-1).

This retains the *named insertion columns* of the triangular tournament tiling, suppressing information within each column. The scalar diagonal specialization further sets all t_i=t.

For odd p, switch to u_i=2t_i-1, an invertible affine coordinate change over Z/p^a. Then
F_i=2^(1-i) sum_(j odd,1<=j<=i) binom(i,j) u_i^(j-1).
For odd i the top coefficient (j=i) is a unit and degree i-1. Even i must pay the smallest odd r=i-j whose coefficient has sufficiently low p-adic valuation.

## 2. Exact degree modulo p and loss from full physical ANF

Let p odd, m=floor(k/2), v_p denote valuation. By Lucas, for even i the least odd r for which binom(i,r) is a unit is p^v_p(i). Thus *both the named insertion and scalar diagonal polynomial* have degree

D_ins(k,p,1)=binom(k,2)-sum_(j=1)^m p^v_p(j).

Scalar equality follows because product of nonzero top coefficients is nonzero in the field. The full physical degree from the peer theorem is binom(k,2)-2m+s_p(m) with base-p digit sum s_p. Therefore the exact degree gap is
(p-1) sum_(b>=2) (p^(b-1)-1) floor(m/p^b).
In particular scalarization first loses degree exactly at k=2p^2: k=18 for p=3, k=50 for p=5, k=98 for p=7. At p=2 the factor is F_i=t^i+(1+t)^i with degree i-2^v2(i), so
D_ins(k,2,1)=binom(k,2)+k-sum_(i=1)^k 2^v2(i).
Gap to peer full binary degree is sum_(b>=2)(2^(b-1)-1) floor(k/2^b), starting at k=4. At k=8, full degree 21, scalar insertion degree 16. Thus the odd prime twofold path structure changes the first hidden carry from 4 to 2p^2.

## 3. Prime-power exact weighted allocation

For odd p and precision a>=1, give each even i a local coefficient valuation budget b_i. The least odd r satisfying v_p binom(i,r)<=b_i is
r_i=p^max(v_p(i)-b_i,0).
Proof: for 1<=r<=p^v where v=v_p(i), binom(i,r)=i/r times product_(s=1)^(r-1)(i-s)/s, and each factor in the product is a p-unit. So valuation is v-v_p(r), proving minimality and attainment at the displayed power (all odd). This includes v=0.

To isolate a nonzero multivariate monomial, total valuation budget is <=a-1. Since factors occupy separate variables, no coefficient cancellation between distinct allocations occurs. The optimal allocation greedily buys the largest marginal degree recoveries: for each even i the descending list is
(p-1)p^(v_p(i)-1), (p-1)p^(v_p(i)-2), ..., p-1.
Combine all these lists into one sorted multiset G. Then the exact degree is
**D_ins(k,p,a)=D_ins(k,p,1)+sum of the largest min(a-1,|G|) elements of G.**
Greedy is feasible because each local list decreases; a predecessor is larger and hence already selected. Saturation occurs at a=1+v_p(m!). At that point degree is binom(k,2)-m, identical to the physical polynomial's saturation.

Compared to the peer's full-arc ladder, which restores p-1 per digit, all larger marginal insertions must first be recovered. Therefore the precise first precision at which insertion coordinates recover the full degree is
**a_recover=1+sum_(b>=2) floor(m/p^b)**.
Before this the gap equals the sum of (g-(p-1)) over still-unbought larger gains, and after it the gap is zero. This is a degree recovery theorem for named insertion variables; identifying them into one scalar modulo p^a may introduce additional coefficient cancellation.

Numerical examples:
- k=18, p=3: insertion degrees 132,138,140,142,144 vs full 136,138,140,142,144; recover at precision 2.
- k=27, p=3: insertion degrees 324,330,332,334,336,338; recover at 2, saturation 6.
- k=125,p=3: starts 7576,7594,7612,7618,7624; recover at 9, saturation 29.
- k=125,p=5: starts 7600,7620,7640,7644,7648; recover at 3, saturation 15.
These named-coordinate degrees are not binary function degrees when variables range across an odd field: the observation is an ordinary polynomial specialization, not the Gowers norm on a full field.

## 4. Replays and structural bridge

Exact binomial coefficients generated for every factor i<=130 over p=3,5,7,11. An independent degree/valuation dynamic program convolves all factor costs across precision a<=12, comparing with the descending gains. All 6,240 comparisons passed. This follows the actual residue budget rather than a floating fit.

Three archive joins: [March Young staircase hooks](https://github.com/eliottcassidy2000/math/blob/83ad66be0d84e132a8e54696b25556fa5bc820a5/05-knowledge/results/staircase_source_sink_s164.out), [narcissistic radix carry channels](https://github.com/eliottcassidy2000/math/commit/614eabf8ec6f32e8120ec90691473403200fb86b), and [S90 simplicial Redei k-nacci](https://github.com/eliottcassidy2000/math/commit/abdb9d8da7ddb806130a31663fd4f6b5d40ffc68). The exact loss at the threshold 2p^2 links digit-carry valuations to physical tournament tiling compression. It complements Weil's exact full physical ANF and Littlewood's matching forest count, not a replacement for them.
