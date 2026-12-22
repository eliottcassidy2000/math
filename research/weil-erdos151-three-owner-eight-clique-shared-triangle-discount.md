# Eight-clique three-owner selectors with one shared triangle per clique

2026-12-22. A second, different sufficient class at k=8, r=3, following [one-light-pair lopsided cluster proof](https://github.com/eliottcassidy2000/math/blob/0c1be6a677d8575cdcc78102c59e3bac2d4cdc68/research/weil-erdos151-three-owner-eight-clique-one-light-pair-lopsided-clusters.md). No light (underowned) pair is required.

**Theorem.** Suppose all nontrivial maximal cliques have size 8 and each edge has at most 3 maximal-clique owners. If every maximal clique shares a triangle with at least one other maximal clique, then #151 holds. In particular the conclusion permits every edge to have exactly three owners. This theorem and the prior one-light-pair theorem are separate global sufficient classes; their arbitrary mixture is not asserted.

Use the same independent uniform pair choices and atomic bad events. For a selector C call a value e *discounted* if some triangle T through e in C is also contained in a different maximal clique D. This is a property of a marked pair choice (C,e), not necessarily a property of e alone. Every clique has at least three discounted choices by the shared-triangle hypothesis.

With r=3, k=8, the old upper count of atoms with fixed choice (C,e) is 120: 6*4 from triangles in C; up to two other owners each supply 6*8 from triangles outside C. If e is discounted, one third vertex of the other owner D lies in C and contributes no triangle outside C. Hence at most 112 atoms with that assignment. Duplicate triangles in multiple other owners only improve this bound.

Use the incompatible-assignment lopsided graph, verified by forcing a compatible atom as in the previous proof. Partition the open neighborhood into three disjoint groups by the first conflicting variable. Each group's independent subsets use at most one alternative value. For discounted choice atoms we need not split by physical owner count this time: assign the larger weight mu1 only to atoms whose ALL THREE selecting pairs are discounted, and mu0 to every other atom. Then every atom prescribing a nondiscounted value has weight exactly mu0, and every atom prescribing a discounted value has weight at most mu1.

Take
```
mu0=169000/1120000000
mu1=169169/1120000000=1.001*mu0
h=(1+mu0)^120-1
l=(1+mu1)^112-1
H=1+24h+3l
L=1+25h+2l .
```
Here l<h. If the fixed atom chooses a nondiscounted value, three or more of the 27 alternatives are discounted, so group factor <=H; if discounted, at least two alternatives are discounted, so <=L. With j discounted values in the atom, its closed-neighborhood independent-set polynomial is at most mu_j+H^(3-j)L^j, mu_j=mu1 if j=3 and mu0 otherwise. The [lopsided cluster theorem](https://arxiv.org/abs/0910.1824), Theorem 6, applies because the ratio to mu_j*28^3 is <9997/10000 for each j.

Exact integer replay:
```python
D=1120000000
a,b=169000,169169
q=28
Q=D**120
h=(D+a)**120-Q
l=(D+b)**112*D**8-Q
assert l<h
H=Q+24*h+3*l
L=Q+25*h+2*l
for j in range(4):
    u=b if j==3 else a
    num=u*Q**3+D*H**(3-j)*L**j
    den=u*q**3*Q**3
    assert num*10000 < 9997*den
    print(j,num*1000000//den)
```
Output 998048, 998859, 999671, 999484. The graph of selected pairs is triangle-free and hits every nontrivial maximal clique. This gives the claimed #151 class without assuming any low-owner pair.

The missing frontier is the all-saturated situation with pairwise intersections of size at most two. This proof prices each literal repeated third vertex, not just the number of edge owners. For larger r,k one can use the same grouped neighborhood estimate with actual overlap sizes, and seek exact rational weights on more than two atom types.
