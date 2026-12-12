# Three-step balls end the short-cycle threshold ladder at one quarter

After the [twelve-cycle threshold](https://github.com/eliottcassidy2000/math/commit/0417d9d001788dfd7a2ebd89bfbe1b1641b27fab), the sharp asymptotic minimum-semidegree threshold for any two disjoint tournament arcs to share a directed cycle of length at most fourteen is 1/4. It stays 1/4 for every larger cap, even with no cap. The transfer lemma below gives a finite and particularly simple routing certificate.

**Three-step ball lemma.** In any tournament of minimum semidegree d, every forward or backward radius-three ball, counting its center, has at least 2d+1 vertices. Therefore if d>(n−2)/4, the tournament has directed diameter at most six: its forward and backward balls at arbitrary centers must intersect. The bound is sharp as a degree guarantee, since two regular groups of size 2d+1 with every comparison directed from the first to the second cannot route back.

Proof. Fix u and put A=N^+(u), X the vertices first reached in two steps, Y those first reached in three. Let p=|A union X|. If p>=2d there is nothing to prove. If X is empty, all outgoing arcs of A stay in A (the vertices of A lose to u), so average outdegree is at most (p−1)/2 and therefore p>=2d+1. Otherwise p>d since |A|>=d. The only possible outgoing arcs from P=A union X to outside P are from X to Y or to u. Averaging outdegrees in P gives
```
d <= (p−1)/2 + |X| (|Y|+1)/p
  <= (p−1)/2 + (p−d)(|Y|+1)/p.
```
So p+|Y|>=p−1+p(2d+1−p)/(2(p−d)). The difference between this and 2d is (2d+1−p)(2d−p)/(2(p−d)), nonnegative for p<=2d. Reverse all arcs for the backward statement.

For two marked disjoint arcs, find one length-at-most-six joining path while avoiding the two other terminals. Find the second after deleting those terminals and the first path's at most five internal vertices. The same ball certificate survives up to seven deletions whenever d>(n+19)/4. Then a common simple cycle has length at most 14. Conversely, choose one arc inside each of two regular groups with all comparisons one way between them: d=(n−2)/4 but the arcs never lie on a common directed cycle. Thus there is no further asymptotic decrease after fourteen.

Together with the previous rungs, the sharp asymptotic thresholds at caps 8/9, 10/11, 12/13, and 14 or higher are
```
2/5,  (3−sqrt(3))/4,  2−sqrt(3),  1/4.
```
This is a tournament analogue of the cycle-connectivity question, not a sparsification theorem for undirected graphs.
