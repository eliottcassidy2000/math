# Distinct native Newton reports at distances h≥8

The [complete native peak-two address frontier](https://github.com/eliottcassidy2000/math/blob/85420f89533420c3506c37e82cf53f8851ecb536/research/project04-native-peak-two-complete-address-frontier.md) allows several addresses to return the same pair sum. Require instead at most one report per unordered native pair and at most one singleton per name. For every h≥8 the exact result at peak 2d is:
```
g < h : impossible;
g = h : g(g+1)/2 addresses, forced complete graph plus all singletons;
g > h : ceil(hg/2) addresses at total rank hgd.
```
The forced complete graph plus singletons also has exactly h native incidences per name, so its total rank is hgd.

## A simple graph that sees proper supports and full signings

Put k=floor(h/2)≥4. On a cycle of n≥2k+1 names, take the simple graph with offsets ±1,…,±k. It has degree 2k. Any k+1 consecutive vertices form a clique, each of which contains at least floor(k²/4)≥k same-sign pairs under any full signing. Each graph edge belongs to at most k such consecutive windows: its shorter cyclic separation is s≤k, and the reverse arc has length >k, so its multiplicity is k+1−s. Summing over all n windows forces at least n same-sign edges. This gives the distance budget at full support with surplus once n>h.

For even h and g>h take n=g. Proper nonempty supports are detected by h crossing edges, since the connected circulant is vertex-transitive and its edge connectivity equals its degree (the [standard cut result and proof route](https://github.com/eliottcassidy2000/math/blob/5ef17bbb6d1c32a4af1437b13440ca35387b8136/research/gilbreath-distinct-two-layer-xor-guards-all-boundaries.md)). At full support the window count above suffices. For odd h and even g>h add the antipodal matching to the offset graph on n=g. The result is simple, vertex-transitive and h-regular; the full-support argument still uses only the original windows.

For odd h and odd g>h start with the even graph on n=g−1, so n≥h+1. Reroute k distinct antipodal edges through one new name and give that name one singleton. A split of the old support still detects at least what the original cut did, since each rerouted crossing yields at least one crossing. When all old names are active, the untouched offset windows still give at least n detections. If just the new name is active it has h incident reports. All old and new names have h incidences and all pairs remain distinct (the replaced antipodal edges had disjoint endpoints). Thus the graph meets the incidence address lower bound also in this case.

## Saturation and impossibility

Comparing two inputs that differ only at one name forces h distinct addresses containing it. Only g are available, counting its singleton, so g<h is impossible and g=h forces all pairs and all singletons. This bank works: for a support of size m the cut and singletons alone contribute m(g−m)+m=m(g+1−m)≥g. When g>h the constructions above meet the lower bound ceil(hg/2) since every address has at most two names.

Unlike concatenating distance-four and distance-six banks, this construction never repeats a report function. The fault addresses are whole returned histogram reports, not physical label errors or arithmetic section obstructions.
