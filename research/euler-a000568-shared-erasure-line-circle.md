# Shared incidence reads: exact on a line, sharp one-attempt gap on a circle

This extends Heraclitus's disjoint-rail observer (d2b1770a459270cfd078e8b7d319cff03e8cf935). Each physical read returns a tuple of named registers, may be attempted once, and can suffer an announced erasure. For necessity, assume a common baseline and an alternative for each register agreeing with it on every read omitting that register. The Jordan swap (t+1,t+1) to (t,t+2) is such a witness in the padded fixed-p model. This does not assert that every synthetic shared read is a native tournament incidence.

Let K be the worst minimum surviving cover size after deletion of at most e named queries. If K is infinite recovery is impossible. On nonempty targets the exact line cost is e+K; for circular intervals the cost lies between e+K and e+K+1. The upper endpoint is attained for one erasure by every even cycle on 2m>=4 registers, when only its edges are queries.

## Proof and compiler on the line

At the leftmost uncovered register query the available interval reaching farthest right; on erasure discard the name and retry. With hindsight this is exactly the standard optimal greedy cover of the final surviving family (with consistent tie breaking). At most K successes and e erasures occur. The general lower bound, for any supports, fixes a static deletion set achieving K and follows the baseline. Erase its queried members until K-1 successes have arrived, then spend all remaining erasures. No cover with K-1 successes was possible and one more success is required. If the strategy never reaches the threshold it has not solved the problem.

The minimum surviving interval cover equals the largest packing of demands with no surviving interval containing two: use the successive leftmost uncovered points selected by greedy. Hence K is the longest ordered demand sequence for which at most e original reads contain two or more selected points. Charge each such read to the earliest consecutive selected pair it covers. When appending b after a, with predecessor c, the new charge is the number of reads with left endpoint in (c,a] and right endpoint at least b; use a sentinel for c on the first pair. Precomputed endpoint counts and a budgeted DP on the last two chosen positions give O(n^3(e+1)) transitions.

## Crossing a circular seam

Cut the circle arbitrarily, split each wrapping arc into a prefix and a suffix, and apply line greedy to the logical pieces. On a failure erase both pieces of that name. On success cache both but advance as if only the chosen piece had been read; any second piece is free when requested. For every static deletion set a surviving cover of size k yields a logical line cover of size at most k+1: of the wrapping arcs keep only the longest prefix and suffix, each of which contains every other fragment on its side. If the two extremes came from the same physical arc, that is the only arc needing two logical pieces. Thus at most K+1 greedy successes are counted, and there are at most e physical erasures.

For the even cycle, deleting any one edge leaves the other perfect matching intact, so K=m. Let the first query succeed, and fix a different edge in the unique perfect matching containing that query. Erase that edge if requested. An m-success cover containing the first edge would have to use that matching, and is impossible: if the chosen edge was never requested it was not acquired, and if requested it was erased. If the erasure has not yet been used when m successes arrive, erase the next query. The certificate needs at least m+1 successes and one failure, exactly m+2 attempts. This is an online obstruction, not a static cover-size gap.

Independent finite check: brute force across 3,482 feasible seeded circular banks/erasure settings (2–6 registers, 4–8 named queries, up to two failures) agreed with the bounds. Two exceeded e+K. The smallest fixture has supports 12,23,34,41 and (K, adaptive cost)=(2,4).

## Three archive transfers

- Petersen repair reserves (0e47dce0...) distinguish what survives any first deletion from what can be selected next using distinct physical names.
- Shared plateau endpoint XOR (5365964a...) similarly needs the two seam fragments tied to a single underlying choice. Here cache them together rather than treating them as independent fault sites.
- Tetrahedral toothpick selector (009086e7...) uses disjoint distinguished arcs: the two perfect matchings in the four-register example are precisely the two competing disjoint-edge choices, and the first successful read commits any tight completion to one.

This is a theorem about observer geometry; it is not a count of unmarked tournaments or a result about prime adjacency.
