# Named-degree read budgets and Eulerian path-return fibers

This follows the [local chronology card](https://github.com/eliottcassidy2000/abstract-structures/blob/13911e6f3d9fac8fa923a982101b4218fae99192/marked-matching-walk/tree-return-local-chronology.md) and the [whole-named-tree reconstruction budget](https://github.com/eliottcassidy2000/math/blob/a22621432f03f800611596f8169d441c52ae38ae/research/returned-tree-chronology-fuss-catalan-and-leaf-bias.md). A history is a named labeled tree on r≥3 vertices with a total order on its edges, read as a product of r−1 transpositions. Condition on one particular resulting r-cycle. Fixing a degree cap D≥2 gives a separate uniform-history model, not a random model of the geometric toothpick process.

## 1. The endpoint gap prices the degree-two fiber

Suppose the named degree report specifies a path, with indicated endpoints a,b at clockwise separation s in the returned cycle. There are binom(r−2,s−1) compatible named paths and exactly A(r−1,s−1) histories, where A is the Eulerian number counting permutations by descents.

By [Goulden–Yong, Theorem 2.2 and Lemma 2.5](https://arxiv.org/pdf/math/0106039#page=5), draw the path as noncrossing chords in the returned cyclic order. When following the path from a, its next edge must be a boundary edge of the remaining polygon: a diagonal to the next vertex separates two nonempty sets of unvisited vertices, and after departing that vertex a path cannot visit both sides without crossing the diagonal. Delete the spent vertex and repeat. Thus the path shuffles the two ordered lists of interior labels on the arcs from a to b, taking b last. Conversely any shuffle works, since each spent edge is a current boundary chord and subsequent chords cannot cross it.

List the edge times along that path. At each interior vertex, the previously visited points occupy the complement of the remaining arc. The predecessor is on that complement and the successor lies in the remaining arc. Choosing the current vertex from opposite ends of the arc reverses the clockwise order of these two chords. The chord-time rule therefore specifies one inequality at every interior vertex, one sense for each side and the opposite sense for the other. The shuffles are exactly the possible ascent/descent strings with s−1 descents, up to reversing the inequality convention (Eulerian symmetry). Summing the numbers of admissible time permutations over the shuffles gives A(r−1,s−1). At r=7 the six path counts are 1,5,10,10,5,1 and the six history counts are 1,57,302,302,57,1. In particular the same degree histogram permits either one or 302 histories depending only on which labels carry the leaf degrees.

## 2. An exact budget for an arbitrary number of named reads

Put L=r−2, B=D−1, and define

    P_B(z)=Σ_(0≤j≤B) z^j,
    Q_B(z)=Σ_(0≤j≤B) z^j/j!,
    F(r,D)=L! [z^L] Q_B(z)^r.

For 0≤k≤r distinct named degree queries, with the returned cycle already known, the best probability of guessing the exact uniform history is

    (1/F(r,D)) Σ_(max(0,L−(r−k)B)≤j≤min(L,kB)) [z^j] P_B(z)^k.

Adaptivity does not improve this result.

**Feasibility.** The feasible excess-degree lists x_i=deg(i)−1 are precisely integers in [0,B] summing to L, for *any* prescribed returned cycle. To realize any such full list, construct a noncrossing tree with those degrees. For r>2 the circle has neighboring labels of degree one and of degree at least two. Remove the first and decrement the second, recurse on the remaining circle, then restore the deleted boundary edge. A noncrossing tree permits a chord-rule chronology: orient its line graph by the required local order inside each star. Any cycle in the line graph lies within one star clique, since those cliques are glued at cut vertices in a tree pattern. A transitively oriented star contains no directed cycle. A total order extending all local comparisons exists and the chord characterization gives the desired return.

**Uniform denominator.** Prüfer sequences give L!/(∏ x_i!) labeled trees of each excess-degree vector. Every labeled tree has (r−1)! edge orders, each producing one r-cycle, and relabeling makes the populations equal for all (r−1)! cycles. Thus the number of histories conditional on the cycle and cap is the total number of bounded-degree trees, F(r,D). This equality is for the whole bounded-degree family; conditioning additionally on a particular named degree vector need not preserve symmetry among cycles.

**Queries.** A transcript of k excess-degree answers can occur exactly when its sum leaves enough room to put the remaining excess degree on r−k unread labels. This holds even when the next label is chosen from the earlier answers: distinct unqueried labels always allow any completion of the requisite list, by feasibility. So every deterministic query tree has exactly the displayed number of feasible transcripts if it uses all k distinct queries. Stopping early cannot help, and randomization cannot improve the optimum of deterministic strategies. The uniform-history decoder gets exactly one correct guess per nonempty transcript, regardless of fiber sizes.

In the unrestricted case with k≤r−1 this simplifies to binom(r+k−2,k)/r^(r−2), and the r-th answer is determined by the others. With all degrees read the numerator is binom(2r−3,r−1). On seven labels that is 462 of 16,807 histories, compared with 1,428 of 16,807 given the whole named tree. Under the subcubic cap, on seven labels the denominator is 14,070 and the numbers of transcripts for k=0,…,7 are 1,3,9,26,66,146,266,266. This is a scope-matched branching bound for the [toothpick unique-parent tree](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/tournament_joint_parity_20261102/toothpick.md), which is subcubic. It does not say its histories, embedding or port chronology are uniformly random.

## Independent finite replay

Enumerate a Prüfer word, recover its labeled tree, then multiply all orders of its edges; retain the standard r-cycle. This finite check through r=7 does not use chord noncrossing, Eulerian counts, or the query formula. Here is the core replay in Python.

```python
from itertools import product, permutations
from collections import Counter

for r in range(3,8):
    orders = list(permutations(range(r-1)))
    target = tuple(range(1,r))+(0,)
    degree_sets = {3:set(),r:set()}
    histories = Counter()
    paths, path_hist = Counter(), Counter()
    for word in product(range(r),repeat=r-2):
        deg = tuple(1+word.count(i) for i in range(r))
        d = list(deg)
        E = []
        for j in word:
            i = d.index(1)
            E.append((i,j))
            d[i] = 0
            d[j] -= 1
        E.append(tuple(i for i,x in enumerate(d) if x))
        count = 0
        for o in orders:
            a = list(range(r))
            for i in o:
                u,v = E[i]
                a[u],a[v] = a[v],a[u]
            count += tuple(a)==target
        if not count:
            continue
        for cap,S in degree_sets.items():
            if max(deg)<=cap:
                S.add(deg)
                histories[cap] += count
        if max(deg)==2 and deg[0]==1:
            s = deg.index(1,1)
            paths[s] += 1
            path_hist[s] += count
    if r==7:
        assert histories[7]==16807 and len(degree_sets[7])==462
        assert histories[3]==14070
        assert [len({v[:k] for v in degree_sets[3]}) for k in range(8)] == [1,3,9,26,66,146,266,266]
        assert [paths[s] for s in range(1,7)] == [1,5,10,10,5,1]
        assert [path_hist[s] for s in range(1,7)] == [1,57,302,302,57,1]
```

This separates the path's surviving leaf marks, the arbitrary tree's named degrees, and the chronology retained by the full partner edge set. It makes no assertion about actual prime gaps.
