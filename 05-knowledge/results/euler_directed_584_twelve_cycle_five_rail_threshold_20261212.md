# Five routing blocks give the sharp directed twelve-cycle threshold

Continuing the [ten-cycle result](https://github.com/eliottcassidy2000/math/commit/c8022ca45ccdc36d55712e1d3fad58c58e2ebc09), the sharp asymptotic tournament minimum-semidegree threshold for any two disjoint arcs to share a directed cycle of length at most 12 (or 13) is
```
a=2−sqrt(3)=0.2679491924...
```
Above (a+epsilon)n the desired cycle exists for all pairs at large n. Just below an there are pairs requiring at least 14. This is another directed route version of #584, not a claim about its undirected density threshold.

## Upper bound: five-step routing after finitely many deletions

Suppose a tournament with minimum semidegree d has no directed u-to-v path of length <=5. Excluding u,v, let A=N^+(u), B=N^−(v), X be the vertices outside A receiving an arc from A, and Z be the vertices outside B sending an arc to B. A, X, Z, B are pairwise disjoint; any forbidden intersection would yield a path of length at most four. Let Y be the remaining interior vertices. From P=A union X to the rest of the interior, the only possible forward arcs are X->Y: A cannot reach Y in one step, and no arc P->(Z union B) can exist under the five-step assumption. Dually the only possible arcs into Q=B union Z from outside it in the interior are Y->Z.

Put M=n−2 and let p be the smaller of |P| and |Q|. Use outdegree on P if it is smaller, and indegree on Q otherwise. The end group in that smaller set has at least d vertices, so its middle group has at most p−d; and |Y|<=M−2p. Averaging the relevant degree on that side, including a bounded terminal contribution, gives
```
d <= (p−1)/2 + (p−d)(M−2p)/p + 2
   = M+2d−(3/2)p−dM/p+3/2
   <= M+2d−sqrt(6dM)+3/2.
```
In the last line use AM-GM on the two p terms. As d/M<=1/2 when A,B are disjoint, the resulting quadratic bound gives d/M<=2−sqrt(3)+O(1/M). Thus semidegree above (a+epsilon)n gives diameter at most five even after a bounded number of deletions. Join the marked arcs by two five-step paths as in the earlier rungs, routing the second path after excluding the endpoints and internal vertices already used by the first.

## Matching obstruction: three equal middle blocks

Take five main groups A,X,Y,Z,B with limiting sizes (a,x,x,x,a)n, where x=(1−2a)/3>0 and a=2−sqrt(3). The identity is a²=3x². Use nearly regular tournaments inside each block. All nonconsecutive pairs of blocks point backward. Put X->Y and Y->Z completely. At A–X and Z–B direct the fraction a/(2x) forward, with both bipartite degrees within O(1) of their means (the cyclic quota construction suffices).

The bottleneck outdegree on A and indegree on B are each (a/2+a/2)n+O(1). The bottleneck outdegree on X and indegree on Z are each (x/2+x+a−a²/(2x))n+O(1)=an+O(1). The central Y gets an entire end block on each appropriate side (incoming from B and outgoing to A), so its two degrees exceed an−O(1); all other main-group directions have an end block or enough middle mass as well. Add two marked sources with outgoing arcs to A only among the main groups, two marked targets with incoming arcs from B only among the main groups, and all targets beating all sources. These four vertices also meet the semidegree bound.

Every source-to-target route must enter A and leave B, and forward motion never skips a group. It needs at least six arcs. Two disjoint marked target-to-source arcs therefore need at least 14 edges in a common directed cycle. The same identity a²=3x² balances the inner degrees and saturates the AM-GM upper bound.
