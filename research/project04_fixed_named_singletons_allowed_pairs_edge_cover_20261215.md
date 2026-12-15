# Named singleton slots turn odd Newton augmentation into a partial edge cover

Fix odd 5≤h<g, g odd. Keep the short-offset cycle-power core (offsets ±1 through ±(h−1)/2) on g named factors. Let H be a graph of **allowed additional pairs**, disjoint from the core. Prescribe exactly the singleton names T and no others. Write U=V\T, and let ν(H[U]) be the maximum matching size using only vertices of U.

The additional pairs must cover U. This condition is also sufficient for signed whole-read distance h, with no matching or independence assumption on the chosen pairs. Therefore the exact optimum, within this fixed core, is
```
pair additions  = |U| − ν(H[U]),
total addresses = g(h+1)/2 − ν(H[U]),
total rank      = d · (hg + |U| − 2ν(H[U])).
```
It is infeasible iff some u∈U is isolated in H (even a neighbor in T suffices). This extends the [matching-only construction](https://github.com/eliottcassidy2000/math/blob/7aceb74034f8dd41f9ed2b046dc0bdd33716d222/research/project04-odd-newton-cycle-power-arbitrary-matchings.md) to fixed singleton ownership and to allowed graphs whose maximum matching leaves a name that cannot be read alone.

**Fault condition.** Changing one name alone forces one added incident report, so U must be covered. In the opposite direction, each name now has at least h incident reports. Single-name supports therefore pass. The complement of a singleton has h−1 crossing core edges and contains a consecutive core triangle, hence adds at least one same-sign detection. Every other proper support has at least h core crossing edges by [the cycle-power cut lemma](https://github.com/eliottcassidy2000/math/blob/eaa5fd849e852c2b8b14a7fbd1c70a0b07459f0f/research/project04_distinct_pair_only_and_singleton_quota_frontier_20261215.md), independently of the added pairs. Under full support, g≥2h−1 is handled by consecutive core triangles. Otherwise there are at least (g+1)/2 added reports because each name must be covered. Only pairs cross the two sign classes, and there are at most floor(g²/4) such edges in the entire simple pair bank. So full-support detections are at least
```
 g(h−1)/2 + (g+1)/2 − floor(g²/4)
 = [g(2h−g)+3]/4 ≥ (3h−3)/2 ≥ h.
```
This proves sufficiency for any covering augmentation, not just for disjoint edges.

**Optimization.** Assign each u∈U to one chosen incident pair. A pair assigned twice must have both endpoints in U, and all twice-assigned pairs form a matching. Thus any allowed augmentation has at least |U|−ν(H[U]) pairs. Start with a maximum matching of H[U]; cover each unmatched u with any incident allowed edge. No two unmatched names can share the same chosen edge, as they are independent in H[U]. This attains the lower bound. At fixed T, adding unused allowed pairs can reach every size up to |E(H)| from the minimum. The rank excess counts unmatched U names at the optimum; an attachment to a singleton name or to an already matched name spends one excess native incidence.

**Same number of singleton slots, different costs.** Take g=7,h=5 and allow only the path 0–3–6 in the complement of the short-offset core. If U={0,3}, one additional pair suffices (total 20 addresses and rank 35d). If U={0,6}, two additional pairs are necessary and sufficient, both incident to the singleton name 3 (21 addresses and 37d). Both choices use five singleton slots. Slot ownership, not slot count, changes the cost.

This is an exact optimization for a fixed Newton backbone. It makes no claim about changing the backbone or transporting terminal-null polynomials between primes.
