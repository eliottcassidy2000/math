# Five vertex energies can finish the six Petersen matching reads

For a rational circulation on the **full** Petersen graph, measure all six perfect-matching energies and the ordinary incident energies at a fixed set of vertices. The target is the entire vector of 15 squared currents, not current signs. Then:

* Every set of seven vertex energies suffices.
* Exactly **30 of the 252 five-vertex panels** suffice: the omitted five vertices induce two disjoint edges and one isolated vertex.
* At least 135 of 210 six-vertex panels suffice; at least 65 fail.
* No panel of at most three vertices suffices. At most five four-vertex panels could work: each is the set of four two-subsets containing one fixed label of the underlying five-set. Their sufficiency is not decided here.

This strengthens the [nine-vertex inverse for arbitrary weights](https://github.com/eliottcassidy2000/math/commit/06768e4aeeaf09bf5ef51a5594ef2fc1e2cc8415) by imposing Kirchhoff's law. Unlike the [two individual current reads](https://github.com/eliottcassidy2000/math/commit/d665253fe3968642711a0d603d40139285aa38fe), it does not pin a deleted star before collecting data. The inspiration is the [fixed integral grid](https://github.com/eliottcassidy2000/math/commit/938d6e7f420afaf8b072d0ab77801532c83df73b), the [marked K3,3 blind spot](https://github.com/eliottcassidy2000/math/commit/ce6f2105341d1949a6df5ba05212c2e8e1a9f6a1), and the [six-label line-graph dictionary](https://github.com/eliottcassidy2000/math/commit/c178c8b2b45bdf0145d1156782e6cd0938cd4167).

## Square-discriminant obstruction

Use the Kneser labeling by pairs from five ground labels. The packet C(e) of a Petersen edge is the set of three Petersen edges omitting the same ground label. Suppose two rational circulations f,g agree on the six matching energies and on the pinned vertex sums. Let y be their difference of incident energies, supported on the omitted vertices. It sums to zero; if it is zero then the known linear inverse already distinguishes the squared currents. Otherwise divide y by a common rational scale so that its entries are primitive integers (at least one odd). Set b_e=y_i+y_j for edge ij. The inverse formula says that the difference of squared currents, rescaled by the same common rational scale times 4, is d_e=b_e+sum_{f in C(e)} b_f.

At every vertex, orient all three incident edges outwards. The three d_i are proportional to u_i v_i, where u=f+g and v=f−g both sum to zero. In an unscaled chart
```text
2 sum(d_i^2) - (sum d_i)^2 = (u_1 v_2 - u_2 v_1)^2.
```
The same expression on the rescaled d is still a rational square, as is its quarter. Since the sum of the d_i is 4 y_v, this quarter is an integer; the sum of d_i^2 is even. Its residue modulo 8 must belong to {0,1,4}. This depends only on y mod 8: changing a representative changes d_i by multiples of eight and the total by a multiple of eight, with even original total, so the numerator changes by a multiple of 32. This test is necessary, not sufficient, for a rational collision.

The whole calculation below classifies the certified panels and adds actual signed integer counterexamples for the other five-panels. The two counterexamples are supported on omitted sets of four vertices, and their S5 translates suffice. It is not necessary to run a bounded-height search.

## Exact replay (Python 3)

```python
from itertools import combinations, permutations, product

V = [3,5,9,17,6,10,18,12,20,24]
E = [(i,j,31^(V[i]|V[j])) for i,j in combinations(range(10),2)
     if not V[i]&V[j]]
A = [[e for e,(i,j,p) in enumerate(E) if v in (i,j)] for v in range(10)]
Q = [[0,4,8,10,12],[0,5,7,9,13],[1,3,7,11,12],
     [1,5,6,10,14],[2,3,8,9,14],[2,4,6,11,13]]
D = [[int(v in (i,j))+sum(E[e][2]==p for e in A[v])
      for v in range(10)] for i,j,p in E]

def dyadic_exclusion(T):
    cols = [[r[v] for v in T] for r in D]
    for x in product(range(8), repeat=len(T)-1):
        if not any(k%2 for k in x):
            continue
        y = x+(-sum(x),)
        d = [sum(a*b for a,b in zip(r,y)) for r in cols]
        for es in A:
            a,b,c = (d[e] for e in es)
            N = a*a+b*b+c*c-2*(a*b+b*c+c*a)
            assert N%4==0
            if N//4%8 not in (0,1,4):
                break
        else:
            return False
    return True

def aut(p):
    return [V.index(sum((1<<p[i]) for i in range(5) if v>>i&1)) for v in V]
def orbit(T):
    return {frozenset(f[i] for i in T)
            for f in map(aut,permutations(range(5)))}

def witness(f,g):
    for w in (f,g):
        assert all(sum(w[e]*(1 if E[e][0]==v else -1) for e in A[v])==0
                   for v in range(10))
    assert all(sum(f[e]**2-g[e]**2 for e in es)==0 for es in Q)
    return [v for v in range(10) if sum(f[e]**2-g[e]**2 for e in A[v])]

T0 = witness([0,0,0,0,-1,1,0,0,0,-1,0,1,-1,0,-1],
             [1,0,-1,0,0,0,1,-1,0,0,0,0,1,0,-1])
T1 = witness([0,-1,1,-1,1,0,1,-2,1,-2,1,1,-1,0,-1],
             [1,0,-1,-2,1,1,1,-2,1,-1,1,0,0,-1,-1])
bad = orbit(T0)|orbit(T1)
assert (T0,T1,len(bad))==([0,1,2,3],[1,3,4,5],65)
assert all(map(dyadic_exclusion,combinations(range(10),3)))
assert sum(map(dyadic_exclusion,combinations(range(10),4)))==135

# Only six orbits on 5-sets; use monotonic failures first.
all5 = set(map(frozenset,combinations(range(10),5)))
can5 = {T for T in all5 if not any(S<=T for S in bad)}
assert can5 == orbit([0,1,2,4,5]) and len(can5)==30
assert dyadic_exclusion([0,1,2,4,5])
assert all(sum(i in T and j in T for i,j,_ in E)==2 and
           all(sum(i in T and j in T for i,j,_ in (E[e] for e in A[v]))<=1
               for v in T) for T in can5)
all6 = set(map(frozenset,combinations(range(10),6)))
can6 = {T for T in all6 if not any(S<=T for S in bad)}
assert can6 == orbit([0,1,2,4,5,7]) and len(can6)==5
# Three measured means seven omitted; all seven contain at least one bad four.
assert all(any(S<=set(T) for S in bad) for T in combinations(range(10),7))
```

The remaining 10 six-vertex panels are those omitting a vertex and its three neighbors; neither the displayed mod-eight filter nor the two collision orbits decide them. The exact 30 count for five panels does not need those undecided cases. The field distinction is genuine: rational-square locality is stronger than nonnegativity in a real drawing. And the target is energy: even all 15 individual squares lose independent signs on disjoint nonzero support components.
