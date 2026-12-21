# Four unequal-rank types of nine-row border obstruction

For a null matching x_i↦y_i, nine distinct matched pairs give an odd border contradiction if Σ_i x_i⊗y_i=0. Following [Euclid's exact seven-row filter](https://github.com/eliottcassidy2000/math/blob/02867164195b934984d158f65faf192fcc6aae07/research/euclid-tower-asymmetric-seven-probe-seven-row-border-obstructions.md), here is the exact unequal-rank case. It applies to the asymmetric search without imposing any symmetry. Rank (4,4) is separate.

Write A and B for the row spaces of the two column matrices, both in F₂⁹. If the ranks are (4,5), orthogonality forces B=A⊥. Choose the nine distinct nonzero columns S on the rank-four side, as a subset of F₂⁴∖{0}; the nine columns determine A up to row basis and order. The columns of any generator for B are distinct nonzero iff A has no words of weight 1 or 2, since such a word is exactly a zero column or equal pair in the dual. Every nonzero functional on F₂⁴ has seven nonzero zeros, so on S it has weight at least 2 and has weight 2 exactly when S contains all seven nonzero points of some linear hyperplane. Thus the allowable S are precisely the nine-subsets containing no full seven-point hyperplane; every one gives a dual pairing, unique up to choice of bases on the two sides and simultaneous reordering. Reverse the sides for (5,4).

There are 4,585 such subsets in the fixed F₂⁴ chart, in four GL₄(2) types. Representatives use binary vector masks:
```
1,2,3,4,5,6,8,9,10       orbit 1680
1,2,4,5,6,7,8,9,10       orbit 2520
1,4,5,6,7,8,9,10,11      orbit  105
2,3,4,5,7,8,9,10,12      orbit  280
```

**All four are primitive:** no proper nonempty subset even gives a dependence (odd or even). If a subset J gives one, the coordinate projection D_J sends A into B⊥=A. Thus A splits over the partition of positions J,Jᶜ. Equivalently the two sets of columns lie in complementary spans of ranks r and 4−r, both positive. But they are distinct and nonzero, so there are at most (2^r−1)+(2^(4−r)−1)≤8 columns in total, not nine. These contradictions are therefore genuinely new beyond the seven-row scan. The calculation classifies local obstructions, not the existence of a full rank-six probe bank.

## Exact orbit replay

```python
from itertools import combinations
V=range(1,16)
def dot(x,y):return (x&y).bit_count()%2
H={frozenset(x for x in V if not dot(x,y)) for y in V}
S={frozenset(s) for s in combinations(V,9) if not any(h<=set(s) for h in H)}
assert len(S)==4585
G=[(i,j) for i in range(4) for j in range(4) if i!=j]
def act(s,i,j):return frozenset(x^(((x>>j)&1)<<i) for x in s)
R=[[1,2,3,4,5,6,8,9,10],[1,2,4,5,6,7,8,9,10],
   [1,4,5,6,7,8,9,10,11],[2,3,4,5,7,8,9,10,12]]
for r,n in zip(R,[1680,2520,105,280]):
    q=[frozenset(r)]
    S.remove(q[0])
    for s in q:
        for i,j in G:
            t=act(s,i,j)
            if t in S: S.remove(t);q.append(t)
    assert len(q)==n
assert not S
```
