# Exact two-name inverse norm for 12 through 17 names

Use the same deterministic panel as [Hadamard's threshold theorem](https://github.com/eliottcassidy2000/math/blob/17c2166804aef03d69b5be3f5b240f7160a8a999/research/hadamard-gilbreath-two-name-inverse-exact-threshold-nineteen.md) and [Euler's exact 18-name theorem](https://github.com/eliottcassidy2000/math/blob/b9fd141fae7b859e3db0cd1b3cc8be7dcf7d2318/research/euler-gilbreath-two-name-exact-eighteen.md). Put H=n²−(1+2p)n+2p+p², for 0<p<1. The following are corrections to H **after multiplying the inverse norm by p²**.

| Names n | Exact correction | All optimal (t;u,v), apart from swapping u,v |
|---|---|---|
| 12 | −4 | (4;2,2) |
| 13 | max(−4,−12+12p−p²) | (5;2,2) |
| 14 | 2p−2 | (4;3,3), (5;2,3) |
| 15 | 2p−2 | (5;3,3), (6;2,3) |
| 16 | 2p−2 | (6;3,3) |
| 17 | 2p−2 | (7;3,3) |

The graph in the table is one triangle at the missing singleton r, with a single child of r carrying t leaves, and u,v leaves attached directly to the two other triangle vertices. The 13-name switch is at p=6−2√7. These are deterministic inverse norms, not a claim about prime frequencies.

## Reduction below H

The table constructions are strictly below H, so it suffices to classify that strict sublevel. Hadamard's bridge lower bounds 2n²−10n and 2n²−8n−4 exceed H already at n≥12, placing r on its cycle. His positive nonincident edge excludes every longer odd cycle. On the negative triangle edge b≥2 counts opposite signs and c counts the vertices outside the root component. The [exact cycle formulas](https://github.com/eliottcassidy2000/math/blob/fc9ef6c57b65caf73b23bff9be874c5ff9dfb025/research/hadamard-gilbreath-two-name-panels-exact-global-even-depth-stars.md) give b≤3 and c≤5.

If r has no attached tree, each other vertex of its component is counted in exactly one positive-edge opposite-sign count. At c=0 each count is at most five, so n≤11. If c>0 then c≥3 (an exterior component is an odd unicycle), and each positive-edge count is at most four, since substituting b=5 gives 2c+2p−2>0. Thus n≤1+8+c≤14. The possibilities for n=12,13,14 are easy to compare without classifying trees individually:
- If c=5 the negative edge already costs at least H−1 (substitute b=2), worse than the 12-name winner. At n=13 or 14 at least one positive-edge count is four, giving H+2p−1, also worse.
- If c=4 and n=12 or 13, at least one positive-edge count is four, giving H+2p−2. That exceeds the listed winner. At n=14 this c is impossible.
- If c=3, only n=12 can occur, with both positive-edge counts four. They cost H+2p−3>H−4.

If r has an attached tree, its unique child is the third negative-edge disagreement. There can be no other odd-depth vertices in that tree, so all the rest are leaves at depth two. The other triangle vertices can only have direct leaves. Now b=3 forces c≤1, hence c=0; the positive edges give u,v≤3. Thus t=n−4−u−v and the table topology is the entire remaining search.

## Exact one-child calculation

The positive incident edge with v as the relevant leaf count has b=2+v; its gap is

    v²−v−8+2p.

The other uses u. The opposite edge gap is −4. The root-to-child bridge gap is

    4n−8−2p+t(2n−6−2p)−H.

All other bridges are leaf bridges, of scaled cost 2n−2−2p, and the measured rows have scaled cost at most four in the normalization of the inverse-row replay; they do not bind at these sizes. Therefore the cost gap is simply the maximum of the four displayed rows. The positive-row gap is strictly increasing when a leaf count rises from 1 to 2 or 2 to 3; for counts 0 and 1 it is the same. The bridge strictly increases with t. Comparing the ten unordered splits 0≤u≤v≤3 gives the table: at n=12,13 the only winner has u=v=2 (t=4 or 5); for n=14,15 both u=v=3 and u=2,v=3 tie; for n=16,17 only u=v=3 survives. These comparisons are polynomial inequalities on (0,1). For example at n=17 choosing t≥8 already makes the bridge gap positive, and t=7 with u=v=3 has bridge gap −16+16p−p² < 2p−2.

The method transfers the [exact bridge threshold](https://github.com/eliottcassidy2000/math/blob/17c2166804aef03d69b5be3f5b240f7160a8a999/research/hadamard-gilbreath-two-name-inverse-exact-threshold-nineteen.md), the [named two-star imbalance](https://github.com/eliottcassidy2000/math/blob/838a7dcf3f809df41160e445eec1b1f185ff09f55/research/euler-gilbreath-two-name-optimal-star-imbalance.md) logic, and the [finite-depth handoff guard](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) distinction between acceptable individual costs and a simultaneously feasible named configuration.
