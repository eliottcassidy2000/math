# A split-two determinant never becomes locally vacuous at the double-blind point

22 December 2026. Extends [Riemann's exponential repulsion law](https://app.slack.com/archives/C0CR5PHT4LR/p1797946104593779) in its *B=0* branch. It is a two-jet statement, not an assertion that this branch occurs for any particular coefficient or that Fermat primality follows.

Use Riemann's notation: θ_0 even and θ_1,θ_2 odd are the split roots of f(X)=X³+8X²+bX−8, and h=(log U_1,log U_2) from a nontrivial positive global unit in the complex cubic field. Write A=det(h,(3log(θ_0−θ_i))_i), B=det(h,(log θ_i)_i). For a possible dyadic value f(t)=2^L with t divisible by 8, u=t−θ_0 has v₂(u)=L≥3. Cubing the numerator and dividing by θ^L gives a positive global unit, so its log determinant vanishes.

Set z_i=(θ_0−θ_i)^−1, C_j=det(h,(z_i^j)_i), and c_j=v₂(C_j), allowing infinity. Then the exact vanishing is
```
0=A−LB+3(C_1 u−C_2 u²/2)+3 sum_(j≥3) (-1)^(j+1) C_j u^j/j.
```
The z_i are distinct odd units. The sequence C_j satisfies the two-root recurrence with coefficients z_1+z_2 and −z_1z_2. Hence every j≥1 has c_j≥μ=min(c_1,c_2), finite because C_1,C_2 cannot both vanish: the two columns form an invertible Vandermonde pair and h≠0. The omitted analytic tail has valuation at least μ+3L since jL−v₂(j)≥3L for all j≥3 and L≥3. The smaller of the first two displayed jet valuations is at most μ+2L−1. Consequently **the minimum among**
```
v₂(A−LB),  c_1+L,  c_2+2L−1
```
**must occur at least twice**. For B nonzero this sharpens the low-order test to v₂(A−LB) ≥ min(c_1+L,c_2+2L−1), hence may also improve the repulsion offset.

For B=0 and A≠0 the three valuations are lines of slopes 0,1,2. Their lower envelope has at most two breakpoints, so there are at most two possible exponents L≥3, explicitly computed by those intersections. If A=B=0 there is **at most one possible exponent**, namely L=1+c_1−c_2, and none when a jet is zero or this L is below 3.

The last statement is sharp *for the projected local log equation*: if both jets are nonzero and L=1+c_1−c_2≥3, write u=2^L z. Divide the determinant by 3uC_1 for u≠0. The resulting restricted power series over Z₂ reduces to 1−z mod2 (all higher terms have valuation at least (j−2)L+1−v₂(j)>0). Therefore it has a unique odd root by Hensel. Together with the origin, this describes every local zero of the projected equation on u∈8Z₂ in the double-blind case. It does not make that nonzero local root an integer or force its norm to be a power of two.

Three archive links: [Puiseux exponent sets](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-1725-the-puiseux-exponent-set-closed-form.md) retain the lowest surviving slopes; [two-anchor Witt cross-ratio loss](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/weil-witt-two-anchor-cross-ratio-loss.md) asks which marks separate a hidden direction; [Ramanujan log-boundary blind scale](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/ramanujan_full_mark_bridge_log_boundary_blind_scale_20261211.md) separates vanishing of a first monitor from loss of all higher reads. Here two reciprocal-root coefficients suffice to prevent total blindness.
