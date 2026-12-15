# Optimal native addresses already at g≥h+1 for every odd h≥5

The [odd-inventory routing construction](https://github.com/eliottcassidy2000/math/blob/c41938208b6fc539c580b1111caaa05c098c4702/research/project04-native-codes-minimal-addresses-odd-factor-count.md) uses a large even bank with marked disjoint odd cycles. The same address optimum holds at **every g≥h+1** for every odd whole-read distance h≥5, including very dense orders where h disjoint triangles cannot fit. The replacement is a counted family of overlapping cliques, which guarantees a full-support margin rather than disjoint witnesses. The distance-three case has its [own complete frontier](https://github.com/eliottcassidy2000/math/blob/32232493c706269b896bcf870bc6fd7d8d7ed504/research/project04-distance-three-native-peak-two-all-orders.md).

Write h=2b+1 and let n≥h+1 be even. The n-factor graph is the circulant with offsets ±1,…,±b and the antipode. It is connected, vertex-transitive and h-regular, hence h-edge-connected by the minimum-shore argument in the [distinct paired-report note](https://github.com/eliottcassidy2000/math/blob/5ef17bbb6d1c32a4af1437b13440ca35387b8136/research/gilbreath-distinct-two-layer-xor-guards-all-boundaries.md). With one pair histogram per edge, every signed difference of proper nonempty support is detected by its cut. For full support the following sharper claim suffices:

> Every two-sign coloring has at least h+b−1=3b monochromatic edges.

## Overlapping clique certificate for full support

Every cyclic window of b+1 successive vertices is a clique. Any two-coloring of that clique has at least floor(b²/4) monochromatic edges. A graph edge belongs to at most b windows (for short offset j≤b it belongs to b+1−j windows, and antipodes belong to none). Hence the graph has at least n·floor(b²/4)/b monochromatic edges, rounded up.

For b≥5 this already gives 3b at n≥2b+2: at b=5 its minimum is 14.4, and for b≥6 the inequality follows from (b+1)(b²−1)≥6b². For b=4 the clique bound suffices at n≥12 and n=10 is complete. For b=3 it suffices at n≥14; n=8 is complete and n=10 follows by starting from K₁₀ (at least twenty monochromatic edges) and deleting at most ten edges. For b=2 it suffices at n≥12; n=6 is complete and the n=8 complement is a cycle, so for a nonconstant coloring at most six deleted edges are monochromatic while K₈ has at least twelve. Constant colorings plainly pass. The two remaining cases are certified by the following complete finite count, up to global sign:
```js
for(const [b,n,want] of [[2,10,6],[3,12,12]]){
  let E=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    let z=Math.min(j-i,n-j+i);
    if(z<=b||z===n/2)E.push([i,j]);
  }
  let m=E.length;
  for(let x=0;x<(1<<(n-1));x++){
    m=Math.min(m,E.filter(([i,j])=>((x>>i^x>>j)&1)===0).length);
  }
  if(m!==want)throw Error([b,n,m]);
}
```
This proves the claim.

## Even and odd inventories

For even g take n=g. Proper support is seen by the cut and full support by the monochromatic lower bound. Every factor appears h times and every read has peak 2d, so total rank hgd and hg/2 addresses are optimal.

For odd g take n=g−1 and route any b distinct antipodal edges through the new vertex v (replace each xy by xv,yv); add one singleton read of v. The old degrees do not change and v has 2b paired appearances plus the singleton. If the old support is split, each routed edge that originally crossed still has at least one crossing. If only v is active, it gives h differences. Finally, if all old vertices are active and v is inactive, no removed monochromatic edge loses its detection: both replacement reads see a nonzero endpoint. If v is active, removing the b edges can lose at most b detections and the singleton adds one, so the certified 3b old detections leave at least 3b−b+1=h. Thus the odd code attains total rank hgd and exactly ceil(hg/2) addresses at peak 2d. No restriction on the parity of the number of lies versus erasures is needed beyond 2f+s+1=h.

One smaller family is also explicit: g=6 works for every odd h≥5. Write h=5t+2u with t the largest odd integer ≤h/5, so 0≤u≤4. Use t copies of K₆ and u copies of the two disjoint triangles on its vertices. Copies are distinct numbered reads. For full support there are at least 6t+2u monochromatic reads. A proper support splitting a triangle has exit count at least 5t+2u. The remaining proper case is precisely one triangle, with at least 10t+u detections (including the monochromatic read inside that triangle); this is ≥5t+2u because u≤4<5t. This is not a classification of all g<h+1.

This remains a finite observer theorem. It does not generalize a returned histogram fault into a coefficient-level error, or turn the Newton comparison into an absolute-shtuka construction.

## Removing the dense-order assumption: all g≥6, odd h≥5

In fact the optimal address count holds for **every g≥6 and every odd h≥5**. The remaining case is large h compared with g, where repeated pair sums are separate numbered reads (already allowed for the replicated path). Here is an additive code construction and its exact signed-distance verification.

First suppose g is even and h≥g−1; the case h<g−1 was proved above. Let t be the largest positive odd integer with t(g−1)≤h, and write h=t(g−1)+2u, so 0≤u≤g−2. Use t copies of K_g and u copies of a disjoint union of two odd cycles of lengths 3 and g−3. All vertices have total degree h. At full support K_g gives at least g−1 monochromatic edges per copy (its minimum is g(g−2)/4), and each cycle layer gives at least two. A proper support splitting either odd cycle has at least two crossing edges in every such layer, in addition to at least g−1 per complete-graph copy. A proper support not splitting either cycle is exactly one entire odd cycle; the complete layer gives at least 3(g−3)+1 detections, including at least one internal monochromatic edge, and each extra cycle layer gives at least one. The total is at least h since t(2g−7)≥u. Thus the repeated complete and odd-cycle layers retain optimal address count hg/2 at any even g≥6.

Now let g≥9 be odd. The earlier dense theorem handles h≤g−2. At h₀=g−2, use the routed K_(g−1) bank on g names with exactly one singleton, and write h=h₀+t(g−1)+2u with 0≤u≤(g−3)/2. Add t copies of K_g and u copies of a g-cycle. The complete layers give at least g−1 detections at every nonempty signed support. The cycle layers give at least two detections for proper supports and at least one for full support. For full support, the routed base has at least
```
(g−1)(g−3)/4 − (g−3)/2 + 1
  = h₀ +(g−3)(g−7)/4
```
detections when the new vertex is active; it can lose at most the removed matching count and gains its singleton. The excess covers all u lost units from cycle layers at full support because g≥9. Thus this bank also gives exactly hgd total native rank, peak 2d, and ceil(hg/2) addresses.

For g=7 use the routed K₆ base at h₀=5. It has at least six detections at full support: under a balanced old coloring at most one of the two removed disjoint edges can lose its monochromatic detection, since both losing would require four old vertices of one sign; under an unbalanced old coloring K₆ has at least seven monochromatic edges before removing either; add the singleton. One g-cycle therefore gives a base at h=7. At h=9, add instead the complement of a 7-cycle, a connected vertex-transitive degree-four graph with edge connectivity four. It has at least four monochromatic edges at full support: K₇ has at least nine and a nonconstant coloring can lose at most five to the removed cycle; the constant case is immediate. Thus h=5,7,9 are all realized, and copies of K₇ add six incidences and at least six detections on every nonempty signed support, completing all odd h≥5.

The only cases not included in this all-budget extension are g≤5. Distinct numbered addresses can implement identical vertex pairs; forbidding repeated functions would be a different model. All optima above use exactly h appearances per factor and at most one singleton overall.
