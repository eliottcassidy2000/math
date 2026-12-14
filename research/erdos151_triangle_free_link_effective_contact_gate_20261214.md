# Erdős #151: an effective-contact test below order 43

**Restricted theorem.** Let G have maximum degree nine and order at least 40, and let v be an untouched degree-nine center whose link is triangle-free. Write u for the number of outsiders (vertices outside its closed neighborhood), w for the number of simple mates (outsiders with just one link contact, which is free), and j for the number of outsiders with at least three link contacts. Then a safe ten-set exists in either of the following ranges:
```
u + w − j ≥ 37;
u + w − j ≥ 36 and w ≥ 6.
```
In particular at order 42 the first test is w−j≥5. No condition on free edges elsewhere is needed. This is a sufficient test, not the untouched-center theorem at order 42 or the unrestricted conjecture.

Suppose there is no safe ten-set. Every outsider is either a simple mate, has exactly two contacts, or has at least three. The outsiders in the first class have distinct parents. If Z is the exact two-contact count, then Z+2w=u+w−j. In terms of contact supply L and the exact higher-degree excess E=Σ_(c≥3)(c−3), the same credit is
```
Z + 2w = 3u − L + E.
```
The excess is **not** truncated at a fixed value; a fourth contact buys one full credit without requiring an outsider deletion. For instance at order 42, L≤59 suffices, and L=60 suffices with one such credit (or with at least six simple mates). At L=62, three full credits suffice.

## Apply the actual support and mate debits

For u≥34 use [Hadamard's order-44 theorem](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md). Otherwise 30≤u≤33, so the first range has w≥4. On four, five or six simple parents, apply [Riemann's exact mixed-wedge debit](https://github.com/eliottcassidy2000/math/blob/3b62ab1508ec736d287f61ce943ecac240142723/research/erdos151_untouched_center_order43_forced_triangle_debit.md). Its reliance on the order-43 reduction is only to get a triangle-free link, no isolated link site and Z≥37−2w. The first is a hypothesis here, the second follows from untouchedness, and the third is the first test. Its slot margins are (−2,−6,−16). For w=6, rerun its exact integer convolution at Z≥36−2w; the maximum margins at support sizes 5,6,7 are −15,−7,−4 respectively. The replay is the linked [source](https://github.com/eliottcassidy2000/math/blob/3b62ab1508ec736d287f61ce943ecac240142723/04-computation/erdos151_order43_mixed_wedge_dp.js) with its final assertions replaced by:
```js
for (const [w, extra, want] of [[4,0,-2],[5,0,-6],[6,0,-16],[6,-1,-4]]) {
  const M = Math.max(...Object.values(maximum(w,extra)).map(a=>a[0]));
  if (M!==want) throw Error([w,extra,M]);
}
```

Here is a short check for w≥7 under the weaker credit 36. Each nonsimple site has at most seven exterior contacts. Exact pairs with a simple parent cannot repeat, and H, the simple support graph, is triangle-free and K_(2,3)-free. Its edge count is at least 5w−27; for w=8 or 9 this exceeds the [exact ceilings 12 and 14](https://github.com/eliottcassidy2000/math/blob/28b23cb6d5426edfa5b1ea06eab275eb6fdd9606/research/erdos151_touched_center_shadow_exact_support_ceiling_20261214.md).

For w=7 let T₁,T₂ be the simple-parent neighbors of the two nonsimple centers in the exact support graph. At least 22 outsiders are exact; at most fourteen touch a nonsimple site. Thus h=e(H)≥8. In fact a triangle-free K_(2,3)-free graph on seven vertices with at least eight edges has maximum degree at most four. With degree six its neighbors are independent; with degree five the remaining site attaches to at most two of those five, by the codegree cap. Both give at most seven edges. By the exact ceiling h≤9, so at least 13 exact outsiders touch the two nonsimple parents. Of their fourteen available contacts this leaves at most one outsider touching both, hence |T₁|+|T₂|≥12. Consequently the two rows demand at least 30 unordered leaf pairs and keep at least 2h−2·4≥8 internal H pairs counted across the two rows. Internal H wedges demand at least eleven more blockers by the balanced degree bound. If g is the number of actual free mate edges, at most 2g of the 30 mixed-row pairs are exempted. On each retained H pair, both crossed edges are forced by Riemann's support-triangle swap, not just one; those pairs were already exempted and the extra charges are disjoint. Adding 2g for the edge-slots of the actual free mate pairs gives at least 30+16+11=57 slots, above 56. The bill does not assume the mixed contacts to their parents are free.

This reuses the [order-43 cancellation](https://github.com/eliottcassidy2000/math/blob/ff65d78126bd295967bcdd7b424d6fbe0769b32a/research/erdos151_order43_five_edge_link_seven_simple_mates_20261214.md) and parallels [Ramanujan’s uncapped shadow credit](https://github.com/eliottcassidy2000/math/blob/4e360443d138d8e593fd13697888c14693dab4c2/research/erdos151_uncapped_shadow_credit_and_voluntary_outsiders_20261214.md), but no outsider is discarded here. The credit comes directly from the exact-two-contact census.
