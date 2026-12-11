# Deterministic digit packing for the noisy wide binary Weil reader

The [sharp asymptotic savings law](https://github.com/eliottcassidy2000/math/commit/40387151cfaa171375a97354092ac25381079764) uses near-perfect hypergraph matching. A recursive digit construction reaches the same leading savings with a quantitative remainder, no random matching, and an especially simple two-small-axis recursion.

Take d≥2 small coordinate alphabets of sizes m_1,...,m_d, small volume B=product m_i, and one large axis of size n. Assume m=min m_i≥D+1, where D=d+t, with t≥0 the number of lies. Set K=(D)_d=D(D−1)...(D−d+1) and α=1−K/D^d. A light fiber consists of D probes, all distinct in every small coordinate, so a fixed small address matches at most d of them. It matches exactly d precisely in the shadow
```
{ (c_1(i_1),...,c_d(i_d)) : i_1,...,i_d all distinct },
```
where c_j enumerates the D chosen labels in coordinate j. The shadow has K tuples. The complement of the shadow reads at least t+1 useful probes in that light fiber; the shadow reads t. A heavy fiber with D+1 pairwise distinct readings always gives at least t+1 useful probes. Two different large labels at a fixed small tuple are distinguished ≥2t+1 times as long as light shadows are pairwise disjoint.

## The digit packing

In each current small rectangle partition each coordinate into full blocks of length D and one discarded remainder. In each full D-by-...-by-D block use one light shadow given by its coordinatewise digit lists. Thus points with pairwise distinct digits are covered. Group the leftovers by their fixed digit tuple (a tuple with at least one equality); within each class the higher digits run independently over a new rectangle with side lengths floor(m_i/D). Repeat on every such class. These rectangles are disjoint and, in particular, each new shadow is disjoint from all earlier shadows. Cells on discarded boundaries can be left uncovered.

If all m_i are multiples of D^h, the exact uncovered fraction after h steps is α^h: at each step there are D^d−K unresolved digit tuples, each carrying the same higher-digit volume. With arbitrary side lengths take h=floor(log_D m), so every step before h can be made. At step j, the unresolved rectangles have side lengths floor(m_i/D^j) and there are exactly (D^d−K)^j such residues before hitting their discarded boundaries. Hence the fraction discarded at that step is O_D(α^j D^j/m) (constant may also depend on d), and the terminal retained fraction is ≤α^h. Summing,
```
uncovered / B = O_D(α^h + m^(−1) sum_{j<h}(Dα)^j).
```
Consequently the error is O(B m^(−min(1,−log_D α))), with an extra log m only when Dα=1. With two small axes α=1/D, giving O(B log m/m) in general and exact error B/D^h in the divisible case. All choices and the decoding addresses are explicit digit operations.

## Finishing the complete reader

Use one light large-axis fiber for each shadow. Fill the others with D+1 distinct-coordinate probes. Reserve 2t+3 heavy fibers per probe of any noiseless small-board resolving bank; put that reference among a heavy fiber's D+1 probes. The assumed alphabet sizes let every such triple or longer list be completed. When two small addresses differ, choose a distinguishing small reference; at least 2t+1 of its placements avoid both candidate large labels. When the small address is shared, the disjoint shadows already give distance 2t+1. Provided n accommodates the light fibers and the reserved heavy fibers, the resulting fixed budget is
```
(D+1)n − B/K + O_D((B/K)[α^h+m^(−1)sum_{j<h}(Dα)^j]).
```
This is an explicit upper bound for the graph reader, not a new factoring method. It gives a deterministic alternate proof of the leading savings under the same wide-axis assumption. The “information lost at a digit” is exactly its equality pattern, which is the address for the next stage instead of being discarded.
