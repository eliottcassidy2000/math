# Petersen seam dependence and the exact cost of all six repair guards

The [nine-clock seam laws](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) identify a uniform minimal marked repair with a uniform spanning tree of KG(6,2). Write C_i for the crossing switch count of the seam deleting all duads through label i. Write δ_i=C_i−5; this is the number of connected components in its Petersen forest minus one. Here are exact joint results, rather than six independent copies of the marginal law.

## Two seams of one minimal repair

**Two Petersen deletions cannot both stay connected.** In fact δ_i+δ_j≥2 for i≠j. Equality has probability 128/(3·5^8), and conditional on equality,
```
(δ_i,δ_j) = (X,2−X),  X ~ Bin(2,1/2).
```
If the first deletion stays connected, the entire second law is
```
C_j | (C_i=5)  ~  7 + Bin(4,1/2) + Bin(3,2/5),
```
with independent terms. Thus its marginal five-switch lower endpoint jumps to seven under the first guard.

To see the joint minimum, let D be the six duads avoiding i,j (three disjoint edges), w the duad ij, and let y count tree edges wholly outside D. Writing e_D for the internal edges of D, the total degree excess on the nine outside vertices is 5−e_D+y. The sum δ_i+δ_j counts that excess and counts w's excess once more. So equality holds exactly when all three core edges are used, y=0, and w is a leaf. Contracting the three core edges leaves a K_(3,8): each of the eight off-core duads other than w reaches exactly one physical vertex in each core component. The vertex w has six leaf attachments. This counts 6·3^7·8²=839808 trees, out of 5^8·3^9=7688671875. On the eight-side vertices, the usual bipartite tree degree generating polynomial after removing one factor per vertex is proportional to (z₁+···+z₈)^2. This follows either by weighted cofactors or the bipartite Prüfer code. Four of these vertices contribute to each seam and w has zero excess, giving the binomial split.

For the full conditional law, the five leaves outside the first Petersen are independently attached to uniform neighbors and its internal tree is uniform. The ij leaf contributes one crossing to the second seam; the other four contribute independent Bernoulli(1/2), since exactly three of six neighbors lie on the other side. In the internal Petersen, the second seam splits a four-vertex independent star from the three matching edges on the other six. Weight each crossing by z. Eliminating the star yields (3z)^4 times a cofactor of L_matching+z(2I−BᵗB/3), with B the four-by-six cross incidence. BBᵗ=2I+J; BᵗB has eigenvalues 6, 2 with multiplicity three, and 0 with multiplicity two. The 0-space is the symmetric matching directions orthogonal to constants, and the 2-space is the antisymmetric matching space. The cofactor is (2z)^2(2+4z/3)^3/6, yielding 6+Bin(3,2/5) independently of the attachments.

As a cross-check for all six seams, their sum is always 56 (each repair edge crosses four seams). Exchangeability and the one-seam law therefore give off-diagonal covariance −94/225 and variance 94/45.

## Comparison-bank version: make r deletions actually connected

Allow extra marked switches, and require the whole graph to be connected as well as r named induced Petersen graphs. The exact minimal number of switch slots is
```
r       0   1   2   3   4   5   6
budget 14  14  16  18  20  23  27
```
This is a restricted-pair comparison bank: each support needs a spanning tree inside its allowed induced graph. In the two-guard case the two induced trees can share at most the three matching edges in their intersection, so they need at least 9+9−3=15 edges, and w lies in neither support and needs one more. Attainment uses all three core edges, a K_(3,4) tree inside each guard after contraction, and one of six edges from w. Exactly 6·(3^3·4²)^2=1119744 marked banks attain 16.

Every switch belongs to exactly two of the six guards, according to the two labels unused by its endpoints. This gives the lower bound ceil(9r/2). For r=3 improve it to 18: each guard pair has at most three shared switches, so at most nine switches can be double-counted. For r=4 improve it to 20: inside each guard the shared-switch graph is a K_(1,3) plus a disjoint six-cycle. To see this, call the two unmarked labels e,f: among the other three marked labels a,b,c, the shared edges are ef joined to ab,ac,bc and the six edges of K_(3,3) minus a matching on the duads ex and fx. Each guard must buy a separately counted bridge, so at least four slots are single-credit and 36 edge credits require at least 20 slots. For r≥3 the union of the guards covers all vertices and the guards intersect pairwise, so connectivity in each makes the full comparison bank connected.

For attainment, label the six symbols 0,…,5, guard the initial r labels, and read the following edge lists. Each entry connects two disjoint duads and can be checked by reachability in each induced ten-vertex graph:
```
3: 01-34 02-45 03-15 03-25 03-45 04-15 04-23 04-35 05-34 12-35 13-45 14-23 14-35 15-24 15-34 23-45 24-35 25-34
4: 01-24 01-45 02-34 02-45 03-14 03-45 04-15 04-35 05-14 05-24 05-34 12-45 13-24 13-45 14-25 15-24 15-34 23-45 24-35 25-34
5: 01-24 01-35 02-15 02-45 03-15 03-45 04-25 04-35 05-12 05-13 05-14 05-23 05-24 05-34 12-35 12-45 13-25 14-25 14-35 15-23 15-34 23-45 24-35
6: 01-23 01-24 01-45 02-14 02-35 03-12 03-14 03-15 03-45 04-12 04-13 04-15 04-23 04-25 04-35 05-12 05-13 05-34 12-34 12-35 12-45 13-25 14-25 15-23 23-45 24-35 25-34
```

The [squarefree support-bank theory](https://github.com/eliottcassidy2000/math/blob/45a36a313921b4dedafc649a900bfd1ebd602ba4/research/witt-complete-comparison-squarefree-three-prime-exact-budget.md) distinguishes a complete pair menu from a restricted incidence chart; here the shared edges are actual physical pairs, and the r=4 surcharge comes from a disjoint union inside each chart. In [the F=U+S arithmetic archive](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md), the squarefree set and prime set similarly require tags before their counts can be added. Here a shared switch really has two named credits, but a missing bridge never receives that double credit. This is a comparison-support toy model, not the full measured Frobenius comparison of the released Lean source or a cross-prime absolute shtuka.
