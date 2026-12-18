# The first circular transport gluing defect needs three atoms per chart

This strengthens [Shannon's three-chart circle transport example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/42e821f95cc84bc7afd3d2a9c9d2b8f9d1a365b4/sources/project-zeros-circle-transport-and-three-chart-obstruction.md). Use the cost c(x,y)=d(L−d) with d=|x−y| on [0,L]. The three charts have equal masses, equal first moments, and unit-weight atoms with a common cardinality. Pairwise cost means each pair can choose its own coupling; a common cost sums the pair costs of a single joint coupling, allowing fractional weights.

## The sharp onset in size and integer width

Two atoms per chart can never give a gluing deficit. Write the sorted two coordinates of chart i as µ±a_i for the common mean µ. For widths a≥b, the difference between the swap and the identity (per one of the two comparisons) is
```
c(a+b)−c(a−b)=2b(L−2a)≥0.
```
So increasing order is simultaneously optimal for every pair across any number of two-atom charts. One atom is trivial.

For three atoms, the first integer widths with a strict common cost excess are:

| charts permitted | least width | chart triple | separate / common |
|---|---:|---|---:|
| repeated coordinates allowed | 4 | (0,1,4), (0,2,3), (1,2,2) | 20 / 22 |
| distinct coordinates in each chart on the interval | 5 | (0,1,5), (0,2,4), (1,2,3) | 28 / 30 |
| distinct locations in each chart after identifying 0 with L | 6 | (0,4,5), (1,2,6), (2,3,4) | 48 / 54 |

In the last row the common mean is exactly the center. All three pair minima are 16 and are unique, but their matchings do not compose. Thus the defect survives even after eliminating repeated circular points and centroid displacement. No asymptotic optimality of the gap ratio 54/48 is asserted.

Each stated common cost is attained by matching all three charts in the displayed order. The following dual certificates certify that fractional mass splitting cannot do better; the three vectors are the potentials on the corresponding charts, in their displayed orders:
```
L=4:  (6,6,6),    (0,−2,2),  (0,2,2)
L=5:  (8,8,8),    (0,−4,2),  (0,4,4)
L=6:  (18,20,22), (0,−4,−2), (0,2,−2)
```
Their sum never exceeds the total three-edge cost at any one of the 27 atoms in the product, so summing over a feasible coupling gives the lower bound. The replay enumerates all smaller integer widths and produces a simultaneous integral optimizer for each. The restrictions on distinct positions apply per chart, not across charts.

## A universal repair budget

For N charts with any common mass, even with no shared centroid, one can always choose a single joint coupling whose sum of pair costs is at most 2(N−1)/N times the sum of separately optimal costs. For N=3 this factor is 4/3. Indeed c is a metric on the quotient circle: follow an arc via a third point, and for its two lengths a,b the triangle slack is 2ab because c(a)+c(b)−c(a+b)=2ab when a+b≤L. For a fixed pivot chart i, glue all the optimal couplings to that chart by conditional independence given the pivot (or by matching common atom indices for equal unit masses). Every nonpivot pair costs no more than the sum of its two legs through the pivot. The total is bounded by N−1 times the optimal star weight. The best star weight is no more than 2/N times the sum over all pairs, by averaging pivots. An exact chart can therefore carry the whole repair, but the cheapest chart depends on named pair costs.

## Tiny integer replay

```python
from itertools import combinations, combinations_with_replacement, permutations, product
from collections import defaultdict
P=list(permutations(range(3)))
def c(L,a,b):
    d=abs(a-b)
    return d*(L-d)
def scatter(L,X,Y,p):
    return sum(c(L,X[i],Y[p[i]]) for i in range(3))
def costs(L,A,B,C):
    sep=sum(min(scatter(L,X,Y,p) for p in P) for X,Y in [(A,B),(A,C),(B,C)])
    lift=min(sum(c(L,A[i],B[p[i]])+c(L,A[i],C[q[i]])+c(L,B[p[i]],C[q[i]]) for i in range(3))
             for p,q in product(P,repeat=2))
    return sep,lift
for mode,stop in enumerate([4,5,6]):
    for L in range(stop):
        T=defaultdict(list)
        chooser=combinations_with_replacement if mode==0 else combinations
        for a in chooser(range(L+1),3):
            if mode==2 and a[-1]-a[0]==L: continue
            T[sum(a)].append(a)
        assert all((lambda ab: ab[0]==ab[1])(costs(L,*abc))
                   for values in T.values() for abc in combinations(values,3))
for L,A,B,C,sep,lift,u,v,w in [
    (4,(0,1,4),(0,2,3),(1,2,2),20,22,(6,6,6),(0,-2,2),(0,2,2)),
    (5,(0,1,5),(0,2,4),(1,2,3),28,30,(8,8,8),(0,-4,2),(0,4,4)),
    (6,(0,4,5),(1,2,6),(2,3,4),48,54,(18,20,22),(0,-4,-2),(0,2,-2)),
]:
    assert costs(L,A,B,C)==(sep,lift)
    assert sum(u)+sum(v)+sum(w)==lift
    assert all(u[i]+v[j]+w[k]<=c(L,A[i],B[j])+c(L,A[i],C[k])+c(L,B[j],C[k])
               for i,j,k in product(range(3),repeat=3))
```

Lateral archive pointers: [golden pentagon pressure](https://github.com/eliottcassidy2000/abstract-structures/commit/e8f6ec549cf1184b5254ff6171b74ff50e6e1431), [circular two-batch erasures](https://github.com/eliottcassidy2000/math/commit/9e064aab1360af854b77bad10c3f011d2922fc35), and [residue-tagged Sidon contrasts](https://github.com/eliottcassidy2000/math/commit/50738cde09dfdd8378f261f20827ffedd66599fa). The transport here still allows freely choosing the coupling, unlike the original Lean pairing. This is not global descent.
