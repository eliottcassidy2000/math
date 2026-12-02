# A threshold is not a renewable seed: square-sum 25 and Chan–Pak 23

[Gerbicz's square-sum result](https://oeis.org/A090461) establishes a spanning path at every order from 25 (and a spanning cycle from 32). The question here is whether a path can be carried forward without changing its old choices, and what that teaches us about the tournament seed. Both problems distinguish existence at each size or height from compatibility of successive witnesses.

## Square-sum: the first permanent existence threshold is not a no-repair seed

At order 24 there is no spanning path. As in the [earlier endpoint-aware certificate](../decoder_prime_square_20260925.md), vertex 25 has exactly two neighbors, 11 and 24. It must be internal in any spanning path, because if it were an endpoint its deletion would leave a spanning path at 24. Thus all ten order-25 paths use the ear \(11-25-24\). The last edge uses \(49=7^2\), which is not available on distinct vertices at 24. Deleting 25 from an order-25 path gives two actual covering paths whose specified ends are 11 and 24; the new ear joins them. This is an endpoint constraint, not just an edge count.

We use the [marked-path census](../session40_marked_ports_square_sum_20261023/square-sum/README.md) as inheritance, and add the compatibility calculation. A move from path \(P\) at order \(n\) to path \(Q\) at order \(n+1\) costs \(|E(P)\setminus E(Q)|\), the number of old path edges that must be discarded. Both paths are spanning at their respective orders, and adjacency alone has no cost. By exhaustive path enumeration up to reversal and a layered minimum-cost recurrence, the results from **any** seed path at 25 are:

| Final order | Number of spanning paths | Paths reachable with zero discarded edges | Least cumulative discarded edges | Least possible largest one-step cost |
|---:|---:|---:|---:|---:|
| 25 | 10 | 10 | 0 | 0 |
| 26 | 12 | 2 | 0 | 0 |
| 27 | 35 | 0 | 2 | 1 |
| 28 | 52 | 0 | 5 | 3 |
| 29 | 19 | 0 | 10 | 3 |
| 30 | 20 | 0 | 11 | 3 |
| 31 | 349 | 0 | 11 | 3 |
| 32 | 392 | 0 | 11 | 3 |

The two minima need not be attained by the same history. At 27 the zero-cost history dies, despite 35 valid paths there. One can instead spend one repair at each of the first two steps. By 28 even a two-repair budget at every step is insufficient. The replay enumerates paths with an exact connectivity pruning criterion and computes both recurrences directly; it does not assume that all surviving paths at a given order are interchangeable.

**Where 24 and the Leech analogy stop.** An order-25 path really does supply 24 ordered edge positions, so it is possible to use the [Golay 24-coordinate carrier](../pisano_figurate_golay_24_20261202/README.md) to label or error-check edits to one marked path. But the square-sum graph itself does not inherit \(M_{24}\). In fact the order-25 graph is rigid: starting with one color, refine a vertex by its old color and multiset of neighbor colors. The successive numbers of colors are \(4,12,23,25\), all singleton at the end, so every graph automorphism fixes every vertex. The simple-group symmetry belongs to a separately imposed code, not to the square-sum adjacency. There is no hidden transitive coordinate permutation that can replace the marked endpoint data.

## Tournament analogue: the two +2 flips cannot share a 25 baseline

**All-orders obstruction.** No tournament can undergo two successive single arc flips with path counts **23, 25, 27 in that order**. Both individual seams do occur. They fail to compose, even allowing arbitrarily many spectator vertices.

The reduction to seven vertices uses the [Busch strong floor](https://doi.org/10.37236/1141) and ordered strong components. A board with count 23 has one nonsingleton component of order six: 23 is prime, the order-five maximum is 15 by enumeration, and the strong minimum at order seven is 25. All other vertices are singleton components. If an arc reversal is internal to the component, exterior vertices remain singletons. If it reverses an arc between different components, it joins the intervening interval into one strong component whenever the interval contains an old strong component: the forward reachability survives the single missing forward arc, since an endpoint in a strong component supplies an alternate directed route, or an intervening vertex does so. Together with the reversed backward arc this gives strong connectivity of the interval. A reversal wholly on one outside chain cannot give 25, because it preserves the original count 23 as an ordinal factor.

Therefore any count-25 board reached from 23 has a single nonsingleton component of size at most seven (the minimum at size eight is 45), containing the original six sites. It cannot contain two nonsingleton components with counts multiplying to 25, since these would both have count 5 and require at least four vertices each. At the second flip, the same interval argument shows that reaching count 27 can only use the current component, or enlarge it to at most seven sites. A flip wholly outside preserves the factor 25 and cannot give 27. Consequently the two flips and all nontrivial components throughout fit on at most seven vertices. Remove the untouched ordinal singletons and append sinks if necessary to reach exactly seven. This preserves all three counts and both arc flips.

The size-seven census verifies the remaining incompatibility. Using least lexicographic fixed-path masks:

| Role of the middle count-25 class | Masks |
|---|---|
| Can come from count 23 by one flip | 45, 75, 928, 1376 |
| Can go to count 27 by one flip | 19 |

The other endpoint 27 itself occurs in seven classes at this size. The replay obtains all classes by normalizing each unlabeled representative along all its Hamiltonian paths, computes heights by subset DP, and tests every arc of each relevant representative. Class relabeling does not change whether a marked flip exists, so the empty intersection is an actual incompatibility, not a gauge artifact. This does not exclude routes that skip 25, pass through more heights, add a vertex, or use more than one arc at a step.

The shared lesson is precise: in the square-sum graph, 25 is an existence threshold but its paths do not all retain the right ports. For Chan–Pak, even the first two desired +2 seams can require **different actual 25 boards**. A renewable seed must name its interface and a repair or replacement rule; a list of the correct absolute numbers will not suffice.
