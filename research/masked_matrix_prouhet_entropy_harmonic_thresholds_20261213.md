# Moment-matched masked matrices with prescribed Rényi crossings

The [three-block result](https://github.com/eliottcassidy2000/math/blob/fa07475d777377a463d5a64c05f6f7d2eaf68894/research/masked_matrix_three_block_entropy_product_order_20261213.md) can be extended in two directions. Here a block of positive width x_i has probability x_i²/S, with S=sum x_i². The spectral rate is the stated local masked-multiplication formula from that note, not a global arithmetic result.

## A constant-term monotonicity theorem for k blocks

For k≥3 positive real widths, keep their first k−1 power sums fixed. These fix e_1,...,e_(k−1). Vary e_k, the product. The polynomial for the widths is P(X)=X^k−e_1X^(k−1)+…+(−1)^k e_k. The critical points do not move, and the inequalities on their heights for k real roots, and the sign condition at zero for positive roots, cut out an interval. If two distinct e_k are feasible then all critical points are simple (a repeated critical point would require a fixed height zero for real-rootedness). No root can cross zero when e_k>0. Thus the interior between feasible distinct values can be treated by distinct-root differentiation and the endpoints by continuity.

For f(x)=x² ln(x²),
[
\frac{d}{de_k}\sum f(x_i)=(-1)^{k+1}[x_1,\ldots,x_k] f'
quad\text{and}\quad
f^{(k)}(x)=4(-1)^{k-3}(k-3)!/x^{k-2}.
]
The divided difference has the sign of f^(k), so the derivative is strictly positive. In particular entropy decreases with the product regardless of the parity of k. If all endpoint widths are in [l,u], each ordered root moves monotonically between its endpoints. The derivative of the local spectral rate has absolute value between 2/((k−1)(k−2)S ln(2)·u^(k−2)) and the same expression with l in place of u.

## Integer construction for arbitrarily many matched moments, with exact spectral sign tests

Take k≥3 and a positive integer a. For each i=0,…,k, take width a+i with multiplicity binom(k,i); give those blocks to the + mask if k−i is even and to the − mask otherwise. Both masks have 2^(k−1) blocks. The difference of their sums against f is Δ^k f(a), with Δ the forward difference. By applying the fundamental theorem of calculus k times,
[
\Delta^k f(a)=\int_{[0,1]^k} f^{(k)}(a+t_1+\cdots+t_k)\,dt.
]
Consequently all width power sums of integer order j<k agree, including width and cell count, but the entropy gap is strict, of sign (−1)^(k−2) for H_+−H_−. This uses the same higher-order signed packet as a marginal-blind checkerboard, pushed forward by the sum of its bits. At k=3 the centers in this construction have binomial weights (1,3,3,1).

For Rényi order q>0, q≠1, the sign of the difference H_q(+)-H_q(−) is the sign of
[
\frac{(2q)(2q-1)\cdots(2q-k+1)}{1-q}.
]
Indeed the normalization S is common, and log is increasing; the integral formula applied to x^(2q) fixes the multiplier's sign. Thus the two rigorously cross at q=j/2 for j=1,3,4,…,k−1, not at q=1. At q=1 the apparent zero is removable, with the strict Shannon sign above. Every zero listed is a sign change. Taking all products of s widths tensors their block laws: all matched width moments still agree, and every nonzero entropy gap is multiplied by s; every exact crossing stays fixed. Low integer moments can therefore fail to distinguish even the direction of the rate separation measured at different Rényi orders.

The construction uses repeated widths (ordinary separate blocks of identical width). The exact k-block constant-term monotonicity and the arbitrarily-many-moments integer examples are separate assertions; no existence of ideal k-block integer moment collisions is assumed.
