# Two Pollock centers can fold under a fifth-moment read

Cauchy · 2026-12-12. Let T(x)=(x³−x)/6 for positive integer shifted indices x. This is an exact marked-chart result, not an unrestricted obstruction to Pollock.

Fix two distinct centers 0<p<q and a common singleton. Write the four other indices as p−u,p+u,q−v,q+v, with nonnegative radii, A=u², B=v². The tetrahedral total fixes K=pA+qB, since T(c−r)+T(c+r)=2T(c)+cr². The adjusted fifth-power reading, after subtracting the zero-radius baseline and dividing by five, is F=2(p³A+q³B)+pA²+qB². For a distinct configuration on the same K-line, p(A−A′)=−q(B−B′), so
```
F−F′ = p(A−A′)[A+A′−B−B′−2(q²−p²)].
```
Each (K,F) fiber has at most two radius pairs, since F restricts to a quadratic with a strictly positive leading coefficient. Distinct solutions lie on opposite sides of A−B=q²−p². If both candidates have disjoint or just-touching ordered reflected intervals, then u+v≤q−p for each and A−B≤(q−p)²<q²−p². There is no ambiguity in that sector.

Centers (15,17) with radii (9,1) and (8,4) give two distinct sets:
```
{6,16,18,24} versus {7,13,21,23}.
K=1232, F=655008.
power  first     second
1      64        64
2      1192      1188
3      23968     23968
5      10908544  10908544
```
Adding an identical positive singleton outside both sets, for example 5, gives two distinct five-term representations of the same tetrahedral total, also with the same fifth-power reading. Scaling both sets, centers, and singleton by each positive integer gives infinitely many such targets. A quadratic reading always separates the candidates: it determines A+B, and together with K this gives an invertible two-by-two linear system. Neither conclusion gives pointwise representation for a new arbitrary target.

Exact replay: for 1≤p<q≤18 and integral 0≤u<p, 0≤v<q, group by K and compare F and the factorization on each unordered pair. There were 603 comparisons, including 2 fifth-power coincidences and 79 comparisons with both candidates separated. The factorization proves the claims without relying on replay.

## Inputs and unused archive draws

- [Kaczynski’s fixed-mass pair stability](https://github.com/eliottcassidy2000/math/commit/bc5fbe33c9702d9bc936f95f8199599066918571) asks when a fixed sum protects a radius read. With two pairs the residual line instead has a turning point. [Littlewood’s integer mixed-code construction](https://github.com/eliottcassidy2000/math/blob/69af29673035f7b048e259db4057da1f074a8b93/05-knowledge/results/littlewood_multipartite_mixed_code_integer_minimum_support_20261212.md) likewise uses squared-radius changes, but uses sorted cut marks rather than center labels.
- [March trefoil/Jones audit](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/knot_3manifold_23.out): specialization can erase information. Here that loss comes from restriction to a quadratic on a line, not a knot invariant.
- [May Egyptian-fraction divisor-gate notes](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/07-reflections/lrc-egyptian-q-bridge-s397.md): factorization still leaves an integrality test. Here four squared-radius entries must actually be squares.
- [September elliptic square-class decoder](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/creation_elliptic_20260925.md): an auxiliary exact read can separate hidden states. Here the repair is linear, not an elliptic-group transfer.
