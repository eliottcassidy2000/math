# Allowing one matching color removes all anonymous crown torsion

Consider an m-color crown repeated K times, m>=3 and K>=1. Keep just the inventories a and b of length m, each totaling K. The exact support matrix S_t asks whether they can be paired with **at most t same-color pairs**, for 0<=t<=K. Hardy's [strict three-color support law](https://github.com/eliottcassidy2000/math/blob/455faf4d721bcb89faaae95308c42bf522e338b6/research/hardy-gilbreath-crown-inventory-boolean-support-smith.md) is the case m=3,t=0.

The complete integer Smith form is:

* t=0: mK−1 unit factors and one factor D=mK(K+1)/2−K², with all remaining factors zero.
* t>=1: exactly 1+m(K−t) unit factors and all remaining factors zero.

Thus allowing even one same-color pair removes *all* cokernel torsion in the support matrix, at every size and number of colors. At K=8,m=3, strict support has rational rank 24 and a factor 44; allowing one match gives rank 22 in every characteristic and no torsion.

## Hall reduction

For partial matching using only opposite colors, a subset containing at least two left colors sees every right site. The only possible positive Hall deficit comes from a single color and is max_i(a_i+b_i−K), truncated at zero. A maximal partial matching can be completed by arbitrary pairs, so this is exactly the least number of same-color pairs. At most one color can exceed K+t. Therefore
     
    S_t(a,b) = 1 − sum_i 1[a_i+b_i>K+t].

## Truncated marginals and integral saturation

For a signed column table x keep its total mass v and its m marginal tails m_i(u)=sum_{b_i=u}x_b for u=t+1,...,K. Define F_i(s)=sum_{u>K+t−s}m_i(u), so F_i(s)=0 for 0<=s<=t. The output at a is v−sum_i F_i(a_i). The transformation from the retained m_i to the nonzero range of F_i is reverse cumulative sum, hence integral unimodular.

Over any field, if a constant plus sum_i g_i(a_i) vanishes on all inventories, each g_i is affine with the same slope. To verify this, in a composition put s units in coordinate i and one in j, keeping K−s−1 in a third coordinate. Moving the one unit from j to i equates the adjacent difference of g_i at s with the first difference of g_j. This covers every s and forces the common slope.

When t>=1 each truncated function has its first two values zero. The affine test shows that the mass and all tails are independent as functionals over every field, so the marginal map has full row rank and every nonzero Smith factor is one. Likewise the output map is injective over every field, since each F_i has two initial zeros; its image is saturated. Their composite therefore has precisely 1+m(K−t) unit factors. This proves the all-characteristic disappearance, not merely equality of real ranks.

For t=0, the full marginals have equal mass v and first-moment sum Kv. Exactly as in the strict three-color case, the common-affine description gives rank mK in every characteristic and saturation of the marginal image. The invisible marginal at modulus ℓ has F_i(s)=lambda*s and v=K*lambda. Its moment condition is D*lambda=0 mod ℓ, where D=mK(K+1)/2−K². That is the only possible nonunit invariant, with the displayed valuation at every prime.

The relaxed support rule is a finite matching model. It neither changes the actual crown arithmetic transfer nor proves a statement about prime gaps.

## Even one relaxed color suffices

Let each color i have its own allowance t_i in [0,K]. A pairing obeying all allowances exists iff a_i+b_i<=K+t_i for every i. To see sufficiency, if there is no positive excess a_i+b_i−K, use a zero-diagonal matching. Otherwise there is exactly one excess color i. A maximum zero-diagonal partial matching leaves precisely d=a_i+b_i−K sites unmatched per shore, and all unmatched sites on both shores must have color i by the single-color deficit. Complete those d pairs without touching any other color's allowance.

Thus the same complement sum uses one threshold t_i per coordinate. If **at least one** t_i is positive, the common affine slope must vanish because that coordinate's function vanishes at both 0 and 1, even though other coordinates may only vanish at 0. Both maps are still saturated over every field. There are exactly 1+sum_i (K−t_i) unit Smith factors. In particular relaxing just one specific color by one removes the **entire torsion without decreasing the rational rank**: there are still mK nonzero factors. Relaxing one match in an unspecified color instead loses m−1 dimensions, as in the main theorem.
