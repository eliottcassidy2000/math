# Recover chronological order by looking at low indegree

An ordered tournament carries a writable bit on each arc at one of $k$ positive distances in a set $D$, and all other arcs point forward. The [four-lag construction](https://github.com/eliottcassidy2000/math/blob/7b6f5a5d7ec18eecdcd3409c78257d2ee67e3bb2/research/tournament_chronology_four_lag_20261213/README.md) gives four bits per new vertex at distances 6–9. The same pattern admits an elementary arbitrary-$k$ theorem and a direct decoder, with no finite state graph:

**If $\min D\ge k+2$, the chronological order is determined by the unmarked tournament for finite orders and for one-sided infinite orders.** For consecutive writable lags this threshold is sharp: $[L,L+k-1]$ works exactly when $L\ge k+2$. Thus the consecutive choice $[k+2,2k+1]$ writes $k$ freely chosen bits per new vertex once these predecessors exist. The sharpness assertion for consecutive intervals is not an arbitrary-set lower bound on the largest lag.

## The decoder

In any remaining chronological suffix, a vertex at position $j$ numbered from zero has at least $j-\#(D\cap[1,j])$ incoming arcs: each earlier vertex contributes an incoming arc unless its lag is allowed to flip. For $j\ge k+1$, this lower bound is at least $k+1$, because it is nondecreasing in $j$ and has value $k+1$ at that first position. The chronological first vertex, on the other hand, has at most $k$ incoming arcs (only one later vertex at each writable lag).

The intrinsic candidate set is therefore the vertices of indegree at most $k$. It is nonempty and lies within the first $k+1$ chronological positions. All pairwise arcs inside that set are forward, since their distances are at most $k$. Its unique source is exactly the first vertex. Delete it and repeat. In the one-sided case all individual indegrees are finite, so the same argument gives uniqueness by induction; this is not a claim of a finite-query oracle decoder on an arbitrary unlabeled infinite presentation. For a finite dense input the indegrees and deletions can be maintained in $O(n^2)$ time, with a scan for the source of a transitive candidate set.

## Consecutive lags are sharp

Suppose $2\le L\le k+1$. Put $m=2L-1$. Rotate the first vertex of a block of $m$ to its end, keeping all other vertices in their original relative order. The only reversed comparisons between the two orders involve the moved vertex, and their two distances are $j,m-j$, one of which lies in $[L,2L-2]\subseteq D$. Therefore a tournament consistent with both orders exists: for each pair, honor the forced orientation in whichever order has a non-writable lag, and choose either orientation if both lags are writable. When $L=1$, a two-vertex swap already works. One can append the same forward tail to extend each counterexample to a one-sided chain.

This is a chronology/bit-carrier result, not a substitute for the [optimal global Rule 30 history tower](https://github.com/eliottcassidy2000/math/blob/40ddf64e04fea9463804464a88a11d42dbed3d19/research/rule30_optimal_row_tower_weighted_hall_20261213/README.md) or its [explicit rigid infinite refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/00d66cc32a78a2a617aea847454d380fd4ad6ffd/rule-30/optimal-rigid-tower-all-orders.md). The early rows still need separate initialization if using lag arcs to encode their physical payload.
