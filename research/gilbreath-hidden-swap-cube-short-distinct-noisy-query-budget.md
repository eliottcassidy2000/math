# A sharp noisy-query budget when hidden swaps can only be read locally

Apply this to the [two-layer independent swap cube](https://github.com/eliottcassidy2000/math/blob/8f3271477172fb130b48d677656ccb98f467cf72/research/gilbreath-two-layer-overlap-independent-swap-cube.md). Its k=2^(j−2)−2 binary swaps are at active prefix addresses 4,8,…,4k in a seed of n=4k+6 cells. All seeds share two exact overlap records, and the target apex parity is the XOR of all k choices up to a constant.

**New constraint:** a fixed bank reads distinct exact contiguous sums, each of at most L cells. There may be f arbitrary wrong answers and s erasures. Put d=2f+s+1 and h=floor(L/4). If
```
    1 ≤ h ≤ k−1,    2h ≤ d ≤ 4h+4,
```
then the exact number of extra queries required on the cube is
```
    k d − h k + h(h+1)/2.
```
In particular for fourteen swaps (depth 61), a bank with intervals of length four through seven needs **29 distinct reads** to correct one wrong answer. Without the span restriction, 21 distinct reads suffice: use two K4 components and a K3,3 on the remaining six active addresses. This is a read-width cost on a synthetic family, not a bound for the prime wall.

## Exact differences, not just their parity

Subtract the known all-unswapped prefix baseline. Only one prefix address for each swap varies, by its binary choice with the same orientation for every swap. Thus each interval is an edge between two prefix addresses; collapse all neutral addresses to a root. An edge between swaps i,j gives x_j−x_i with the appropriate orientation. In particular exact responses here are ternary differences, not merely XORs.

For any two assignments, the support of the nonzero coordinate differences is a set S of swap vertices; every edge across its cut has different responses. If the desired parity differs then |S| is odd. Conversely for any odd S, compare the all-zero assignment to the indicator of S. Every internal edge cancels even as an integer, and the changed answers are exactly the cut edges. The minimum distance between opposite target parities is therefore precisely the minimum odd-set cut size in this addressed graph. The usual error/erasure argument gives the threshold d. This connects the actual swap choices to the [charged-cut query theorem](https://github.com/eliottcassidy2000/math/blob/46f3ba2855321a040c77b9bb361053bab8feb6f5/research/gilbreath-overlap-error-correcting-coefficient-cuts.md), without replacing integer answers by hypothetical bits.

## Lower and upper budgets coincide

Every singleton swap needs degree at least d. Only interval edges between active addresses pay for two such incidences. The available active graph is the h-th power of a path on k vertices, with hk−h(h+1)/2 edges, and no pair can be queried twice. Summing the singleton requirements gives the stated lower bound.

For the construction, use **all** allowed edges between swap addresses and attach each swap to enough distinct neutral addresses to give degree exactly d. The active degrees are at most 2h≤d. Each active address has at least 4h+4 possible nonidentical prefix endpoints within distance 4h: the closest active address to either end is at least four away, and the two-sided available span is minimized at an end of the active range. Therefore d≤4h+4 makes the padding possible, using actual different intervals even when their neutral endpoints collapse to the same root.

For a nonempty swap set S the induced active graph has at most h(|S|−1) edges: order its vertices and charge each edge to its later vertex, with at most h earlier neighbors and none for the first. The constructed cut consequently has size at least
```
    d|S| − 2h(|S|−1) ≥ d.
```
This protects every nonempty swap cut, hence in fact can recover the whole hidden assignment. The lower bound applied only to the requested parity, so no stronger reconstruction requirement was smuggled into the optimum.
