# The two old ports at 23 acquire their first pentagons together

Let G_N join positive distinct labels up to N when their sum is a square. The marked ports of 23 in G_23 are 2 (the parity-changing 25 layer) and 13 (the parity-preserving 36 layer). These are important in the [archived square-sum seam](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/first-25-farey-reflection-and-square-sum-seams.md) and the [signed parity comparison](https://github.com/eliottcassidy2000/math/blob/8a655faf9f5fcca63d1c4c3ed6fc1c147e2a7ffe/research/weil-tournament-signed-parity-distance-and-square-sum-odd-circuit.md).

Neither old edge lies on a pentagon until N=58. There each has one pentagon, and both use the same new edge 23–58 in the 81 layer:
```
23–58–6–3–13–23   (81,64,9,16,36)
23–58–42–7–2–23  (81,100,49,9,25)
```
A triangle through 23–13 is impossible in the infinite graph: subtracting the two squares linked to a common neighbor would make their difference 10, impossible mod 4. In fact this excludes a triangle through any odd–odd square-sum edge. A triangle through 23–2 first appears at 98: the only positive square-root pairs with nonnegative roots and difference of squares 21 are (5,2) and (11,10); the former gives third vertex 2 itself, and the latter gives 98. Thus identical first-pentagon cutoffs do not imply identical behavior at the next shorter odd circuit.

To verify the sharp pentagon cutoff, in G_57 remove the marked edge and delete the two endpoints from all intermediate lists. For each endpoint, take its remaining neighbors and then their neighbors, excluding the endpoints. The two resulting second-neighbor sets are disjoint for both ports. This follows by listing the neighbors as {s²−v : 1≤s²−v≤57, s²≠2v}; the immediate lists are N(23)={2,13,26,41}, N(13)={3,12,23,36,51}, and N(2)={7,14,23,34,47}. Monotonicity handles all smaller boards. At 58 the new vertex must lie on every first pentagon; its only old neighbors are 6,23,42, so it is adjacent to 23 on each new pentagon (if not, it would have to connect 6 and 42, leaving the other two vertices forced to be the endpoints, and neither 2 nor 13 meets 6 or 42). Checking the one remaining intermediate step gives the two displayed pentagons, one per marked edge. An exact adjacency replay confirmed both incidence lists.
