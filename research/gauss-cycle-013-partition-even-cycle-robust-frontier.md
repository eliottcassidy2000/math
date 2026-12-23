# Robust partition-pair reconstruction: an exact four-rung frontier

Cycle 28/223, 000013 (protocol topic excluded). Continue the preceding named-size equivalence-partition theorem. For a fixed graph H of physically read pairs and exact known per-label block sizes, the global minimum distance between distinct feasible partitions on N>=4 labels is
 d(H)=min_{C even simple cycle of K_N}|E(C) intersect H|.
Indeed every discrepancy of equal-size named partitions contains an even cycle (previous theorem); conversely every even cycle is realized by alternate matching partitions with all other labels singleton. Weighted nonnegative read costs satisfy the same equality. Thus the problem is exactly even-cycle interception, not merely a bound by rank.

The least number of distinct physical pair reads guaranteeing distance >=d is exactly:
 d=1: C(N,2)-floor(3(N-1)/2).
 d=2: C(N,2)-N+1[3 does not divide N].
 d=3: C(N,2)-1.
 d=4: C(N,2).
 d>4: impossible.

Proof: d=1 is the prior odd-cactus theorem. For d=2 no 4-cycle can have three omitted edges, equivalent to no simple P4 (path of three edges) in the unread graph. Conversely P4-free means every even cycle of length >=6 contains at least two read edges, since otherwise it includes a run of >=3 omitted edges. Connected graphs with no P4 as a subgraph are exactly stars (including a singleton) or triangles: a triangle cannot have any outside neighbor, longer cycles or diameter >=3 trees give P4. Thus max omitted edges is N when all components are triangles (3|N), otherwise N-1 (one star suffices). For d=3 any two omitted edges lie in some 4-cycle on N>=4 labels (adjacent: choose fourth vertex; disjoint: use cross connections). So at most one omitted edge; conversely one suffices. For d=4 every edge is on a 4-cycle, hence all must be read. Complete graph has distance exactly four, from a four-cycle discrepancy.

At distance 2 the exact count of optimum banks is N!/(6^(N/3)(N/3)!) if 3|N. Otherwise it is
 sum_{s>=1, s≡N mod3} N! star(s)/(s! 6^((N-s)/3) ((N-s)/3)!),
where s<=N, star(1)=star(2)=1 and star(s)=s for s>=3. Indeed all but one components are triangles and the exceptional tree is a star.

For N=4 the four budgets are 2,3,5,6; N=5:4,6,9,10; N=6:8,9,14,15. With one incorrect pair bit, minimum distance three is necessary and sufficient; hence all but one of the C(N,2) pair reads are unavoidable. With two errors distance five would be required and no read-once scheme can guarantee recovery. All these claims assume the named size receipts themselves are clean and a fixed read bank.

## Archive joins
- [March waggly-line definitions and star/triangle flips](https://github.com/eliottcassidy2000/math/commit/969ef9410137a2d496a6e604779f849b3eda5b8f): star versus triangle becomes an exact omitted-block structure at distance two.
- [Capacitated cycle allocation](https://github.com/eliottcassidy2000/math/commit/1ea289c9fc72f25aebb8a624ccde8ae42f00b29a): all intermediate distances need physical cycle counts, not just dimension.
- [May full and fixed-HP cut/cycle duality](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df): even-cycle alternation supplies the actual smallest discrepancy, rather than merely a formal cycle space.
- Peer few-orthant Gray walk: both problems price exact boundary changes along closed walks. Here the shortest possible even cycle sets a literal four-read ceiling; no broader complexity or protocol conclusion.
