# A sharp directed eight-cycle threshold for tournaments

A tournament analogue of the [ordinary eight-cycle connectivity question in Erdős #584](https://github.com/1337isnot1337/solved-conjectures/pull/1439). In the undirected question the density is that of an arbitrary graph and one may pass to a subgraph. A tournament already has all comparisons, so the relevant density is minimum semidegree d=min_v min(d^+(v),d^-(v)). The directed version must also respect ports: two arcs with a common tail or a common head cannot belong to any simple directed cycle, whereas an incident directed two-edge path can.

**The asymptotically sharp threshold is 2/5.** In an n-vertex tournament with d>(2n+7)/5, every pair of disjoint arcs lies in a common simple directed cycle of length at most eight. Every incident directed two-edge path lies on a common directed cycle of length at most five. Conversely, there are tournaments with d=(2/5)n−O(1) and two disjoint arcs that cannot share a directed cycle shorter than ten. In particular 2/5 cannot be lowered for lengths eight or nine. At every d>(2/5+epsilon)n both conclusions hold for all sufficiently large n. No density threshold for the original undirected problem is claimed here.

## The upper bound: a path certificate that survives deletions

In an N-vertex tournament with minimum semidegree d0, if u has no directed path to v of length <=3, put A=N^+(u), B=N^-(v). The sets are disjoint, each has size at least d0, and all arcs between them point from B to A. Every vertex in A also loses to u and v. Its average outdegree in the full tournament is therefore at most
```
(|A|−1)/2 + N−|A|−|B|−2
 <= N−(3/2)d0−5/2.
```
Comparison with d0 forces d0<=(2N−5)/5. Thus an induced subtournament with at most four deleted vertices still has directed diameter at most three if d>(2n+7)/5.

For disjoint arcs a->b and c->d, first join b to c by a directed path of length at most three while excluding a,d. Then join d to a by a path of length at most three, avoiding b,c and the at most two internal vertices of the first path. Concatenation is a simple directed cycle of length <=8. For an incident path a->b->c, just join c to a while deleting b, giving length <=5. The path order matters: routing both simultaneously without reserving the marked ports is not justified by an unmarked diameter bound alone.

## The matching obstruction: both directed routes need four steps

For m>=1 take regular tournaments on A,B,C of sizes 4m+1,4m+1,2m+1. Orient the core B->A->C->B. Add two source-marked vertices b,d and two target-marked vertices a,c. Both sources beat A and lose to B,C. Both targets beat A,C and lose to B. Orient every target toward every source; orient within each pair arbitrarily. The resulting n=10m+7 tournament has minimum semidegree 4m+1, as seen on A (outdegree) and B (indegree), and all other requirements are at least that large.

Any directed source-to-target path must get to B before its first target, and it must first enter the core through A. The only route from A to B without already hitting a target goes through C. Thus each source-to-target path has length at least four. A common directed cycle for a->b and c->d must contain two such paths, b to c and d to a, in addition to the given arcs. Its length is at least ten. Ten is attained by taking disjoint A,C,B representatives for the two routes. The same graph therefore exhibits a literal gap between ordinary cycle availability and compatibility of two directed ports.

The transferred idea from #584 is to require the joining routes to live in the retained graph. In a tournament that becomes a small fault-tolerant routing inequality, whose sharp obstruction is a three-block return with two persistent exceptional ports.
