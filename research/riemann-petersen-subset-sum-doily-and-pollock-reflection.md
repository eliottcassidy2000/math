# Petersen constraints force a full 15-triple sum system

Source prompt: [Zhuang–Li–Cai–Yang, arXiv:2612.28414](https://arxiv.org/abs/2612.28414).
The transfer is from their target-complement reflection to a sparse additive
set. This note concerns unrestricted integer labels first, then figurate labels,
not a proof of Pollock or a claim about the preprint's formalization.

## Exact reflection band for the five Pollock families

Let F(n) be tetrahedral, octahedral, cubic, icosahedral, or dodecahedral,
with n>=1. Let B_N={F(n): N/3 < F(n) <= N}. The largest subset of
B_N avoiding N as a sum of distinct elements has size
|B_N| - 1_{N in B_N} - R_2(N), where R_2(N) counts unordered distinct
pairs in B_N summing to N. The pairs form a matching by the reflection
x -> N-x; three terms are too large, and the singleton N never participates
in a pair. The count of optimal subsets is exactly 2^R_2(N).

Write D F(n)=A X^3+B X+C. In the five orders above,
(D,A,B,C,X) are (6,1,-1,0,n+1), (3,2,1,0,n),
(1,1,0,0,n), (54,5,3,8,3n-1), (54,9,-9,0,3n-1).
Put H=D N-2C. For H>0 a pair determines u=X+Y dividing H; then
3A XY=A u^2+B-H/u. Thus each positive divisor of H gives at most
one unordered pair. This yields R_2(N)<=tau(H)=O_epsilon(N^epsilon)
uniformly for large N. Exact factor search uses the quadratic roots,
the original n chart and band, and excludes equality. For F(n)=a n^3+O(n^2),
the maximum is a^(-1/3)(1-3^(-1/3))N^(1/3)+O_epsilon(N^epsilon).
If the lower boundary is moved to N/4, distinct triples also matter.
On [1,X] there are only O(X) such target/triple incidences total, since
there are O(X^(1/3)) candidate labels, so the mean triple count is bounded.
This is not a uniform upper bound and does not imply prescribed-target
representation.

## Exact Petersen spill from ten star equations to fifteen

Number graph edges in the following order:
[[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],[7,9],[3,4],[3,8],[8,5],[4,0],[4,9],[9,6]].
The six perfect matchings are
[[1,3,5,8,9],[4,6,8,11,12],[0,2,5,6,13],[1,4,7,10,13],[0,7,9,11,14],[2,3,10,12,14]].
Each edge lies in two of the six, and the associated pairs of matching
indices are exactly the 15 edges of K6:
[[2,4],[0,3],[2,5],[0,5],[1,3],[0,2],[1,2],[3,4],[0,1],[0,4],[3,5],[1,4],[1,5],[2,3],[4,5]].

Let W be any rational assignment to the 15 edges for which each of the
ten Petersen vertex stars has the same sum T, with T allowed to vary.
The unsigned vertex-edge incidence matrix B has rank 10 over Q:
a left nullvector changes sign along every edge, and the graph is connected
with an odd cycle. Since B sends the all-ones edge vector to 3 times
the all-ones vertex vector, the space BW in Q*1 has dimension 6.
Each matching indicator belongs to this space. Their Gram matrix is 4I+J
(each matching has five edges; each distinct pair shares one), hence they
form a basis. Consequently for six uniquely determined parameters a_i,
edge ij in the matching-index K6 carries exactly a_i+a_j and T=sum_i a_i.

Under this map the ten original stars are ten distinct perfect matchings
of K6. The other five perfect matchings of K6 therefore force five
additional distinct triples with the same target (as label sets, provided
the edge labels are distinct). In Petersen coordinates these are
[[0,8,10],[3,11,13],[1,6,14],[5,7,12],[2,4,9]].
They are also complements of the five maximum independent sets of vertices:
the 4-vertex side supplies four star sums, and subtracting from the six
star sums on the other side leaves twice the three internal-edge weights.
These five triples partition the labels. Independent of this proof, the
resulting 15 points and 15 lines are the duad–syntheme model of the
generalized quadrangle GQ(2,2), with points the pairs of K6 and lines its
perfect matchings.

Taking a_i=4^i rules out every other distinct-label triple summing to T:
each digit in the sum is at most three, so equality forces every index
to occur once. An overall integer translation puts the 15 labels above
a quarter of the translated target, below the target, and too close to
each other for any pair to sum to the target. Thus the whole target
hypergraph can be exactly these 15 triples. At least five deletions are
needed to avoid the target (the five disjoint extra triples). Exactly
five suffice: fix a vertex of K6 and delete its five incident pairs.
In fact there are exactly six optimal deletion sets. If five deleted
edges hit every matching of K6 they hit each exactly once, since each
deleted edge covers three matchings and there are 15 matchings. Two
disjoint deleted edges can be extended to a matching, so the five edges
are pairwise intersecting. A pairwise intersecting family of five edges
is a star. This gives an exact avoidance number of 10 for this bank.

## Sharp integer spread 29

An exact finite calculation: the smallest spread of distinct integer edge
labels realizing all 15 forced and zero accidental triples is 29.
One normalized label bank in the edge order above is
[21,9,26,15,13,7,11,23,0,10,28,14,19,20,29], target 49.
The other minimal bank is its mirror, as unordered labels; translating each
entry by 100 raises the first target to 349 and places every entry in
(N/4,N]. As a control, width 18 already admits all 15 distinct labels
and the ten star equations but necessarily has >=19 triples.

Why the search is exhaustive: a_i+a_j integral for every pair implies
all a_i-a_j integral (compare two pairs through a third index), and
the a_i are distinct. Reordering them and subtracting the least a
leaves integers 0<b<c<d<e<f. Subtracting the least pair sum translates
labels; all triple tests are translation invariant with the corresponding
target translation. The spread is e+f-b, so a specified spread fixes f.
The catalogue enumerates all b,c,d,e between 1 and D with f=D+b-e>e.
Columns below: spread, six-parameter shapes, shapes with distinct pair
sums, minimum triple count (if defined), shapes with exactly 15.
14 50 0  0
15 70 0  0
16 105 0  0
17 140 0  0
18 196 6 19 0
19 252 10 19 0
20 336 20 18 0
21 420 32 18 0
22 540 50 17 0
23 660 84 17 0
24 825 100 17 0
25 990 166 16 0
26 1210 204 16 0
27 1430 298 16 0
28 1716 332 16 0
29 2002 492 15 2

```python
from itertools import combinations
for D in range(14,30):
    total = distinct = exact = 0
    low = None
    for b,c,d,e in combinations(range(1,D+1), 4):
        f = D+b-e
        if f<=e: continue
        total+=1
        a=(0,b,c,d,e,f)
        W={x+y for x,y in combinations(a,2)}
        if len(W)!=15: continue
        distinct+=1
        T=sum(a)
        k=sum(T-x-y>y and T-x-y in W for x,y in combinations(sorted(W),2))
        low=k if low is None else min(k,low)
        exact+=k==15
    print(D,total,distinct,low,exact)
```

## Control graphs and the unsolved bridge

For K3,3, use the 3x3 matrix [[0,4,8],[5,6,1],[7,2,3]] with
row and column sums 12. Those are six designated triples, but this
particular labelling has extra arithmetic coincidences. Unlike Petersen,
no extra triple is forced by the equations: deleting three edges
disconnects only if they form a star; if the remainder is connected a
linear combination of rows zero off the three positions alternates its
coefficients between shores and so vanishes on all original edges.
For K5 the analogous statement concerns sets of four edges: any deletion
of four which disconnects is a star; a connected bipartite remainder
requires a 2+3 cut and the deleted edges then lie inside both shores.
Alternating coefficients cannot give positive 1 on both shores.
The same argument rules out any extra forced quadruple, and the displayed
logic concerns rational row span, not small palette optimization.

The Pollock bridge still missing is a pair-sum grid consisting entirely
of one figurate sequence at positive indices, or another integer-to-figurate
transfer preserving the necessary named sums. Cubic reflection works
exactly in the two-term band, but the Petersen circuit highlights what
must be retained when ternary interactions enter.

Archive comparisons: [pairing planes](https://github.com/eliottcassidy2000/math/blob/e933cc67a7166df4be856a8071aeac3ecebb60f8/research/pollock-petersen-pairing-planes-exact-neighborhood-mass.md);
[tournament endpoint subset sums](https://github.com/eliottcassidy2000/math/blob/main/session212/cycle-audit/AUDIT.md);
[old Petersen product experiments](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/petersen_product_4polytope_20261001.py).
