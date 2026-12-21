# Jointly optimal trusted and optional prime-cap witnesses

Extend [Hardy's missing-check certificate](https://github.com/eliottcassidy2000/math/blob/9ba421c29c5464051e5ddb4f66daf400ef7311da/research/hardy-gilbreath-prime-cap-witness-deletion-threshold.md). At the original cap, minimize first the number of trusted interior primality checks, then the total length of the witness list at that trusted budget. The greedy scarce-window stab minimizes the first coordinate but can lose in the second. An exact shortest path optimizes both.

## Reduction to a weighted ordered graph

Write A=(p_0,…,p_N) for allowed primes, endpoints trusted, D for the maximum full jump. Put R_i=max{j:p_j≤p_i+D}. A scarce window has R_i<N and R_i−i≤e. Its candidate points are indices i+1,…,R_i. If there are no candidates in such a window, the actual prime list itself fails the cap. When minimizing the number of trusted primes, every trusted interior point must lie in the union of scarce windows: the minimum set only has to stab those windows, and any unused point could be removed from the trusted set while taking the full optional list. This concerns minimal **number** of trusted points, not minimal total reads when extra trusted points are permitted.

Make vertices 0,N and the allowed locations in that union. An increasing edge a→b represents consecutive trusted points. An edge is feasible iff no scarce window begins at i≥a and ends below b, meaning R_i<b; equivalently b≤min {R_i : i≥a, i is scarce}, or no restriction if there is no such i. To see necessity, delete all optional witnesses in that window. For sufficiency, within (a,b) include all available points; every window not already closed by the trusted b has demand e+1 and therefore has enough allowed optional points. No failed jump can cross a trusted point.

On an edge let g(a,b) be the minimum optional count in (a,b), given by the standard rightmost interval multicover greedy over i=a,…,b−1 with R_i<b. As the endpoints are trusted, these lists can be optimized independently and glued without double-charging an endpoint. Charge the edge (1,g(a,b)) if b is interior and (0,g(a,b)) if b=N. The standard lexicographic shortest-path recursion on this ordered graph gives (minimal trusted count, minimal optional count at that count); add one per segment for its right anchor as in Hardy. Keeping only the best vector into each vertex is exact, since future costs depend on that vertex but not on its preceding path.

## The aligned million-gap cap segments

The same eight endpoints and caps as Hardy, with the anchor accounting unchanged:
```
missing checks    trusted minimum   best total   total if trusted locations are chosen greedily
1                 118               241511      241511
2                 777               365034      365203
3                 3027               487664      488897
```
For two missing checks the per-segment optima are 1995, 3477, 7522, 11868, 22472, 43420, 87390, 186890; for three they are 2575, 4551, 9523, 15819, 30049, 58183, 117126, 249838. With one missing check the scarce windows are singletons, so their union forces the trusted set. With two missing checks, joint optimization saves **169** witnesses at the unchanged optimal trusted count of 777.

Exact replay: sieve all odd primes through 16,290,089, split at 37,957; 80,603; 168,781; 359,783; 767,029; 1,663,457; 3,598,319; 7,659,347; 16,290,089. Use twice the half-gap caps (36,43,43,57,66,74,77,77). Compute R by a monotonically advancing right pointer. The smallest scarce endpoint obtainable from each index is a backward suffix minimum. Candidate edges follow from that bound; on each edge, scan i from a, and when fewer than e+1 already selected locations are in (i,R_i], add the rightmost unselected indices until the deficit vanishes. Stop when R_i≥b. The replay scores 2810 candidate transitions for two deletions after pruning arcs whose trust count already exceeds the best at their right endpoint. For comparison it also applies that same edge-cost procedure to the rightmost scarce-window stabbing path.

## Scope and transfer

The [ordinary boundary-crossing price](https://github.com/eliottcassidy2000/math/blob/0e48411935c272ad3d320c1fc3fb54ec590f0a51/research/euler-gilbreath-cap-cover-exact-boundary-crossing-cost.md) concerns fault-free witnesses with supplied endpoints. The [shift-register decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-bands-as-shift-register-edges.md) is the analogy for keeping precisely the future-relevant state, here the current trusted anchor. The [laminar parity fault calculation](https://github.com/eliottcassidy2000/math/blob/649852f5c1320673172b8b394bf1bed927a4fa57/research/hardy-gilbreath-laminar-driver-count-and-report-faults.md) uses another separator, but neither optional witness deletions nor the trust budget are raw parity faults. This result only certifies specified finite prime-gap caps; it does not price the separate top-parity or height observations.
