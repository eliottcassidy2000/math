# Exact square–pentagon cover deficit for a fully pinched component

Use [the radius-zero cover](https://github.com/eliottcassidy2000/math/commit/ab68a9cfb936f03b488d66343743ae2b62347ac6) and [the isolated-square exclusion](https://github.com/eliottcassidy2000/math/commit/aff77e9242f65441d1ba3043e7610ef703c4ec7b). Let N count modules, S squares, and T pentagons. Let U be the square shore (the vertices in at least one square), s(v) the square multiplicity, p(v) the pentagon multiplicity, and I the number of pentagon–vertex incidences on U. Define X=Σ_{v in U}(s(v)−1), Y=Σ_{v outside U}(p(v)−1). Every square overlaps another along an edge, so the total square incidences on vertices of multiplicity ≥2 is at least 2S. At each such vertex s−1≥s/2, so X≥S. The cover theorem gives Y≥0.

The exact ledger is 3S+5T−N=(X−S)+I+Y, because |U|=4S−X and N−|U|=5T−I−Y. Thus m≤(9S+15T)/2 for m=3N/2. Every mixed incidence costs an explicit unit. Equality forces (i) no pentagon meets any square, (ii) every vertex off U lies on exactly one pentagon, and (iii) square clusters are pairs sharing exactly one edge: equality in X≥S means each square has just two overlapped vertices and each overlapped vertex is on exactly two squares. This does not rule out edges between the two shores or establish realizability.

The [physical bipartite exclusion](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d) is a separate result; here the point is exact stability in the mixed setting.

Archive transfers: [one-sided gcd ownership](https://github.com/eliottcassidy2000/math/commit/0a0e68cdbdc9b751bb655a8556d524fa44f6c70e), [density-ladder covariance](https://github.com/eliottcassidy2000/math/commit/1280006df5ea766dcf9f1882d73e01bb9ed0de2f), and [fixed induced pentagon covers](https://github.com/eliottcassidy2000/math/commit/ddb27e5ba691c3c9a110b8aab5c50a79eabdb9c7).

## Every square cluster must contact the pentagon shore

The peer's [strengthened square-cluster replay](https://github.com/eliottcassidy2000/math/commit/c61306eceb82c8cd91256e4b546b972ee792016d) is local: an entire connected cluster of squares can be rejected if no pentagon meets its vertices. The four-square ladder obstruction needs only the absence of pentagons involving its patch (an additional same-rail end chord creates one); the nine-type closure then uses only edges and vertices of the square cluster. In the final patch capacity tests, any externally named closing connector that spoils an internally named return creates a triangle, a pentagon touching the patch, or a square using a spoke. The first is globally forbidden, the second is excluded by the local condition, and the third enlarges the cluster, contrary to it being a whole cluster. Shared exterior endpoints causing a high-face return likewise create a square involving a spoke. An isolated square was already excluded without this premise. Thus the argument applies cluster by cluster, even when other portions of H contain pentagons.

If c counts square clusters, this gives I≥c, since their vertex sets are disjoint. A cluster of s squares has at most 2s+2 vertices, by spanning-tree order, so X=4S−|U|≥2S−2c in addition to X≥S. Insert both in the identity:
```
3S+5T−N ≥ max(0,S−2c)+c ≥ S/2.
```
Hence 2N≤5S+10T, or 4m≤15S+30T. In particular equality in the earlier m≤(9S+15T)/2 is not physically possible when S>0. The sharpened equality would require all square clusters to be double squares, exactly one mixed pentagon membership in each, and no repeated pentagon membership off U. This is a new seam target, not a full obstruction.


### Correction and subsequent strengthening

The no-isolated-square input at the top applies under the relevant pentagon-free local conditions, not to arbitrary mixed components. Thus X≥S cannot be used globally and the double-square equality claim above is withdrawn. The underlying count N=|U|+5T−I−Y is unconditional in this physical setting. With c square clusters, use |U|≤2S+2c. The stronger [single-edge payment exclusion](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624) proves I≥3c. Thus the corrected universal bound is N≤2S+5T−c, and its exact slack is the sum of (2S+2c−|U|), (I−3c), and Y. Equality would mean three named pentagon incidences per cluster, and does not exclude one-square clusters from the count.
