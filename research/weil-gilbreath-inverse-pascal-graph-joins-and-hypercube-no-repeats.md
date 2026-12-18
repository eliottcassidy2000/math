# Named inverse-Pascal reads on a graph, with a sharp no-repeat cube law

The [inverse-Pascal fixed/adaptive comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/04800ac01d822f92301bbbcbcbda9ab022711024/abstract-concepts/gilbreath-inverse-pascal-coordinate-fixed-adaptive-fault-budget.md) solves complete or adjacent comparisons inside a residue lane. Any comparison graph with repeatable physical reports has one exact interpolation parameter, a minimum T-join. If repeats are forbidden, the Boolean-address cube has a separate sharp budget.

## Arbitrary comparison graph, independent repeats

Let x be an arbitrary binary labeling of a finite undirected graph, and let T be the nonempty set whose bits are to be XORed. A query reads the XOR of the endpoints of a named edge. If a graph component contains odd |T|, the target is invisible by complementing that component. Otherwise let τ be the minimum number of edges in a subgraph whose odd-degree vertices are exactly T (a T-join). To correct t wrong reports and e known erasures the exact budgets are
```
fixed:    (2t+e+1) τ
adaptive: (t+1) τ + t + e.
```

For a flip set U the target changes iff |U∩T| is odd, when the report distance is exactly the query multiplicity on its boundary. The [Edmonds–Johnson T-join dominant theorem, equations (3.2), (3.5), (3.6)](https://web.eecs.umich.edu/~pettie/matching/Edmonds-Johnson-chinese-postman.pdf) says that any nonnegative edge weights putting at least one unit on every such cut have total at least τ. Dividing a successful fixed bank's multiplicities by 2t+e+1 proves the lower bound. Reading every edge of a minimum T-join 2t+e+1 times attains it because XOR of the true edge bits of that join is the desired target.

For the adaptive lower bound, pad the tree to the putative maximum M. Erase its first e reports, then answer honestly from a fixed word until the final t reports. If M<(t+1)τ+t+e, the nonerased honest prefix has size below (t+1)τ. The same cut theorem gives a target-changing flip set whose cut was read at most t times on the prefix. Switch to its word for the final t reports. Each world explains one side of the transcript honestly and the other side with at most t lies. If there are too few available reports for any stage, use all remaining reports in that stage and the same argument (the prefix may be empty). For equality, process minimum-join edges in sequence. If r lies remain, wait for a value to appear r+1 times on that edge, ignoring erasures. It is the true bit and all contrary replies debit the remaining lie budget. There are at most (t+1)τ true reports counted, at most t lies and at most e erasures.

## Boolean cube comparison, no repeated mask

Take an m-bit dyadic block; only addresses that differ in exactly one high bit may be queried, with the lowest ℓ bits fixed within a lane. The target is the inverse-Pascal coefficient at index j, with support T={i : i⊆j}. Write h=popcount(j >> ℓ), b=m−ℓ, and N=|T|/2. If h=0 the target is invisible (one mark per occupied lane). If h≥1 and d=2t+e+1, the exact **fixed distinct-edge** budget is
```
N d                        if 1 ≤ d ≤ h;
N (3d−2h)                  if h < d ≤ b;
impossible                  if d > b.
```

Proof in one occupied lane: T is an h-dimensional face with fixed outside-bit values (zero in the submask convention). Its h internal coordinate directions give h edge-disjoint perfect matchings, each a T-join. For each additional outside direction, move across that coordinate, use a perfect matching on the translated face, and return across the same coordinate. That gives a T-join consisting of disjoint length-three paths. Choose different outside directions for different additional joins, so all their edges are distinct. Every target-changing cut crosses each chosen join. This constructs the asserted bank lane by lane.

For the lower bound, each target singleton cut must have at least d queried edges. Summing over target vertices gives at least N d reports as usual. When d>h, each target vertex additionally needs at least d−h queried edges in outside-coordinate directions, since it has only h possible inside neighbors. Those edges are counted once and give at least 2N(d−h) reports. Now partition the entire lane into fibers by pinning the h free bits of T and allowing all outside bits to vary. Each fiber has exactly one target vertex, so the cut of each fiber has at least d reads. These cuts count only edges in inside-coordinate directions, each report at most twice. They force a further N d reports, disjoint from the outside reads. Sum over occupied lanes. If d>b, a target vertex has fewer than d physical edge addresses, and its singleton cut is impossible.

Example: in an eight-bit block with ℓ=0, at address 128 one clean cube edge suffices. With one wrong report (d=3), repeated cube reads cost three, while distinct cube reads cost **seven**, the original edge plus two disjoint three-edge detours. The line-adjacent model costs 384 fixed reads for one wrong report at this address; it is not the cube model.

The [raw driver threshold](https://github.com/eliottcassidy2000/math/blob/f09b0d0486f6e500fcfab75405b05f50a16105ae/research/littlewood-gilbreath-source-fault-threshold-and-rule90-pullback.md) puts errors before the transform and therefore does not reduce to these independently faulty edge reports. The [known-reserve graph classification](https://github.com/eliottcassidy2000/abstract-structures/blob/0ddb31ede1b07d106f705583527078af4f05b8c4/concepts/exact-vs-noisy-traces/gilbreath-known-reserve-distance-two-graph-classification.md) demands cuts of negative charge, not odd intersections with one named T. Neither these query bounds nor the distinguishability of one coefficient bounds the actual prime-gap parity or divisibility runs.
