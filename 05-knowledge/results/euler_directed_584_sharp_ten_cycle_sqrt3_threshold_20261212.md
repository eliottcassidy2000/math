# The next directed Erdős #584 rung: ten cycles and a sqrt(3) threshold

Following [the sharp tournament eight-cycle rung](https://github.com/eliottcassidy2000/math/commit/dec83eb06d510ef53f09c5f8880eb964ca2a4be5) inspired by [the undirected #584 eight-cycle analysis](https://github.com/1337isnot1337/solved-conjectures/pull/1439), the sharp asymptotic minimum-semidegree threshold for any two disjoint tournament arcs to share a directed cycle of length at most ten is
```
c=(3−sqrt(3))/4 = 0.316987298...
```
Above (c+epsilon)n all disjoint pairs share a cycle of length at most ten. There are tournaments at semidegree cn−O(1) with two arcs needing twelve. Thus the same threshold applies to an eleven-cycle length cap. This is a directed tournament result, not an undirected subgraph implication.

## Four-step fault-tolerant routing, sharp at first order

In an N-vertex tournament suppose u cannot reach v in four steps. Let A=N^+(u), B=N^−(v). They are disjoint and B->A. Partition other unmarked vertices into X, those receiving an arc from A, and Y, those receiving none. No arc can go from X to B (it would close a four-step path), and Y->A. Put P=A union X, Q=B union Y, M=N−2, p=|P|, q=|Q|, x=|X|, y=|Y|. The only possible arcs from P to Q are X->Y. Neither u nor v receives an arc from P: every member of P is reached from u in at most two and hence cannot beat v; X misses N^+(u) and so does beat u, however. Similarly some arcs from v into Q are possible from Y's definition, and are counted as terminal errors. Bounding both terminal contributions by two per vertex gives
```
d <= min((p−1)/2+xy/p, (q−1)/2+xy/q)+2,
x<=p−d, y<=q−d.
```
Choose the smaller side p<=M/2 (use incoming degree if it is Q). Then d<=F(p)+3/2 with F(p)=M−p/2−d(M−d)/p. If d>=M/4, F is increasing for p<=M/2, since d<=M/2 and d(M−d)>=3M²/16. Thus
```
d <= M/4+2(M/2−d)^2/M+3/2.
```
Writing z=d/M, the limiting inequality is 2z²−3z+3/4>=0, whose relevant root is c. In fact the additive constant gives d<=cM+O(1). Therefore diameter at most four survives any bounded number of deletions when semidegree exceeds (c+epsilon)n for n large. To join a->b and c'->d', first find b to c' avoiding a,d', and then d' to a avoiding b,c' and the first path's at most three internal vertices. This gives a directed cycle of length at most ten.

## Matching four-block obstruction

Take main groups A,B of size an+O(1), and X,Y of size xn+O(1), where a=c and x=1/2−a, accounting separately for four marked vertices. Use nearly regular tournaments inside each group. Between nonconsecutive groups direct all arcs backward in the chain A,X,Y,B; direct all X->Y. On A–X choose the fraction a/(2x) pointing A->X, distributing these edges as uniformly as possible at both ends. On Y–B choose the same fraction pointing Y->B. Such balanced bipartite arc counts are obtained by giving each vertex on the A or B side its rounded quota of consecutive vertices on the other side, advancing a cyclic pointer after each quota.

The bottleneck degrees in A and B are respectively outdegree and indegree, equal to (a/2+a/2)n+O(1). In X the outdegree and in Y the indegree are
```
(x/2 + x + a − a²/(2x))n+O(1)=an+O(1),
```
using a²=3x² at the chosen root. All other main degrees are at least an−O(1): for example X has indegree from B, internal X, and some A, and Y's outdegree is dual. Add two marked sources with outgoing arcs to A only among the main groups; add two marked targets with incoming arcs from B only among the main groups. All targets beat all sources. Their semidegrees are at least an−O(1).

A source can enter the main graph only at A and can reach its first target only through B. No forward arc skips a group, so every source-to-target route needs at least five arcs. Choose two marked arcs target->source with disjoint endpoints. A common directed cycle requires two five-step returns and hence length at least twelve. The same square-root identity a²=3x² that saturates the upper cut estimate balances the inner degrees here.
