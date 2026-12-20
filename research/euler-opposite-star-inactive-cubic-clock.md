# The inactive staircase register returns at cubic order

The [rank-one clock derivative](https://github.com/eliottcassidy2000/math/blob/57ad422506a234892484a2cf23167f0ce879a85c/research/gilbreath-opposite-star-cauchy-rank-one-clock.md) has an exact update for its moving vector. Use its notation A=diag(1,…,m), L, K, v, w and log-odds t. Set B=(I+L)^−1. At every t,
```
w′ = (I−2K) A w / 2.
```
Indeed v′=Av/2 and B′=−wwᵀ/2, while AL+LA=vvᵀ. From v=(I+L)w one gets BAv=(2B−I)Aw+w(vᵀw); the last term cancels in differentiating w=Bv.

At the fair clock, let H be the active parity (same parity as m) and G the other parity. Write C=K_(G,H)(0), and u=C A_H w_H(0). Since K has diagonal blocks I/2 at the fair clock,
```
w′_G(0)=−u,  w′_H(0)=0,
K_GG(t)=I/2 + (t³/6) u uᵀ + O(t⁵).
```
The cubic coefficient follows by integrating K′_GG=w_G w_Gᵀ/2. The complement identity from the source makes K_GG(t)−I/2 odd, so there is no quartic term. In particular, for any nonempty set S of inactive lengths its entire joint inclusion probability changes by
```
Pr_t(S included)=2^(−|S|) [1+(t³/3) Σ_(i∈S) u_i² + O(t⁵)].
```
Expand the corresponding determinant around I/2. A further distinction: two inactive bits have covariance −t⁶ u_i² u_j²/36 + O(t⁸), by the two-point determinantal identity. Thus marginal response and within-register dependence start at different orders. The formulas allow individual leading coefficients to vanish; they do not presume every inactive length responds.

At side m=2, the active bit is 2 with w_2²=3/4 from the distance-variance budget, and the cross-kernel entry obeys C²=1/8 from Var(D)=3/4. Hence u_1²=3/8 and the inactive inclusion probability is 1/2+t³/16+O(t⁵). This concerns the uniform shortest path sampled at independent binomial time, not a uniform interval state or a prime-run assertion.