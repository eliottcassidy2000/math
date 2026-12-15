# An optimal unrestricted two-audit panel is a balanced theta

For the [bridgeless first-panel syndrome model](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md), suppose there are N labeled sites and the first batch must use precisely N+1 distinct comparisons, be connected and bridgeless. Follow-up comparisons are arbitrary vertex pairs, not necessarily dyadic. For N≥3 whenever a simple such graph exists, the exact smallest worst-case second batch is
```
ceil((N+1)/6).
```
For N=3 no simple N+1-edge first graph exists; from N=4 onward the balanced theta construction works.

Indeed the first graph is bicyclic. Since each vertex has degree at least two, Σ_v (deg(v)−2)=2. After suppressing degree-two paths its shape is either two cycles meeting at one degree-four vertex or three internally disjoint paths between two degree-three vertices. A dumbbell between two loops would have a bridge and is excluded. The first shape has two series classes (its two full cycles); the second has precisely three (the paths), including a singleton class if one path is a single edge. Thus the largest class has size at least ceil((N+1)/3). A singleton class needs no follow-up but this lower bound is at least two. In the unrestricted one-batch model, resolving t≥2 suspects costs ceil(t/2), by the cyclic interval result. This gives the stated lower bound. For any N≥4, take the path lengths differing by at most one with total N+1. They then are all at least one, at most one length can be one, and the theta is simple on N sites. The largest class has exactly the target size. The arithmetic identity ceil(ceil((N+1)/3)/2)=ceil((N+1)/6) finishes the comparison.

This shows the N/4 final-batch cost after the overlapping dyadic audits is not an unrestricted consequence of choosing N+1 initial reads: three nearly equal series classes would cut it to about N/6. It does not assert that the required graph and interval chords can be embedded as allowed dyadic cells; that is a separate, sharp construction target.
