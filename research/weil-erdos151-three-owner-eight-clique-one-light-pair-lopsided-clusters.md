# Three-owner, eight-clique selectors with one light pair per maximal clique

2026-12-22. A strict improvement in the r=3, k=8 gap of Hardy's 3r cluster threshold, using a lopsided value-class neighborhood and two atom weights. References: [previous uniform two-owner theorem](https://github.com/eliottcassidy2000/math/blob/528b0fd90332338dd517a9970292d5bbacc1c9d6/research/weil-erdos151-uniform-two-owner-cliques-local-lemma.md), Hardy's independent general owner-count extension in Slack (1797960536.642209), and [Bissacot–Fernández–Procacci–Scoppola, Theorem 6](https://arxiv.org/abs/0910.1824). Existential theorem; no algorithmic claim for the lopsided improvement.

**Theorem.** Let every nontrivial maximal clique have size eight, every original edge have at most three maximal-clique owners, and every maximal clique contain at least one edge having at most TWO owners. Then G has a triangle-free spanning clique selector, proving #151 for this class. No overlap-degree restriction. The theorem leaves the fully three-owner eight-clique case open.

## 1. Lopsided dependency and exact grouping
Independently choose one physical pair X_C uniformly from every maximal clique C. There are q=28 choices. As before an atomic bad event is a triangle with an assignment of three distinct maximal-clique owners selecting its three distinct pairs. Each atom has probability q^(-3).

The lopsided dependency graph connects two atoms precisely when they prescribe DIFFERENT choices for some shared clique variable. To verify the defining inequality, force the choices of atom A on a sample of the independent variables. Every nonadjacent atom B compatible with A that held before this forcing still holds afterward. Thus for any set of such B, the probability of avoiding all of them conditional on A is no larger than their unconditional avoidance probability. Bayes gives the desired lopsided conditional upper bound for A.

In the open neighborhood of an atom A, assign each neighbor to the FIRST of the three variables of A at which its prescription conflicts. This makes three DISJOINT groups. Inside each group, neighbors prescribing different alternative pair values are pairwise adjacent in the lopsided graph. An independent subset of a group therefore chooses a subset of just one alternative-value class. Inside that class we may ignore all internal conflicts to get an upper bound.

For atom weights mu_B, the independent set polynomial of the group's neighborhood is bounded by
```
1 + sum_{e alternative value} (prod_{B prescribing e in the group}(1+mu_B)-1).
```
Because the groups are disjoint, the product of their bounds also bounds the open neighborhood polynomial. The closed neighborhood has one additional independent set, the singleton A, contributing mu_A. This is the important distinction from the ordinary dependency-clique bound.

## 2. Count atoms by global owner count of their chosen pairs
Call an edge light if <=2 owners, heavy otherwise (3 owners). An atom is type-heavy if at least two of its three chosen edges are light; its weight will be slightly *larger* than other atoms because it has fewer conflicting light alternatives available. Count atoms prescribing X_C=e.

For a heavy pair e, triangles wholly in C admit at most 4 assignments of the other two selectors (each <=2 choices outside C). There are at most two other maximal cliques containing e, and a triangle in one of these but outside C admits at most 8 assignments (the other two selectors each have <=3 choices, cannot both use that other owner). Each owner supplies at most 6 third vertices. Counting with multiplicity across owners is an upper bound. Total <=6*(4+2*8)=120. If the atom is type-heavy, both other pairs are light: the corresponding bounds are 1 and 3, so <=6*(1+2*3)=42 such atoms.

For a light pair e, there is at most one other owner. The total <=6*(4+8)=72. For a type-heavy atom at least one other edge is light, giving bounds 2 and 5 for the distinct other-owner assignments. Hence <=6*(2+5)=42 type-heavy atoms. These bounds need no restriction on original triangles that lie in multiple maximal cliques; counting them more than once only weakens the upper bound.

Take exact positive weights
```
mu0=16900/112000000
mu1=17069/112000000=1.01*mu0
```
Use mu1 for type-heavy atoms and mu0 otherwise. Since mu1>mu0, the maximum product in each alternative-value class is attained under our count upper bounds:
```
h=(1+mu0)^78*(1+mu1)^42 - 1  (heavy alternative)
l=(1+mu0)^30*(1+mu1)^42 - 1  (light alternative).
H=1+26h+l
L=1+27h.
```
If A chooses a heavy edge at C, at least one of the other 27 choices is light by hypothesis, so the group factor <=H. If A chooses a light edge, all 27 other choices may be heavy, so <=L. Note l<=h. These inequalities apply even if a clique has many light edges.

If atom A selects j light edges, its closed-neighborhood polynomial is at most mu_j + H^(3-j)*L^j, with mu_j=mu0 for j=0,1 and mu1 for j=2,3. The lopsided cluster-expansion criterion is therefore verified if
```
[mu_j + H^(3-j)*L^j] / (mu_j * 28^3) < 1    (j=0,1,2,3).
```
The four inequalities hold EXACTLY, not from floating point.

## 3. Integer certificate
```python
D=112000000
a,b=16900,17069
q=28
Q=D**120
h=(D+a)**78*(D+b)**42-Q
l=(D+a)**30*(D+b)**42*D**48-Q
H=Q+26*h+l
L=Q+27*h
for j in range(4):
    u=a if j<2 else b
    num=u*Q**3+D*H**(3-j)*L**j
    den=u*q**3*Q**3
    assert num*1000 < 999*den
    print(j, num*1000000//den)
```
Output 0 994088; 1 998998; 2 993993; 3 998902. This gives strict slack for all four atom types. An independent BigInt replay passed. Bissacot et al. Theorem 6 gives a positive probability of avoiding all atoms; the resulting selected pair subgraph is triangle-free and covers every maximal clique, hence #151.

## 4. Meaning and remaining problem
The ordinary symmetric cluster count is q^2>=27/4 * 6*20 =810; at q=28 it fails (784). The unweighted lopsided group bound also narrowly fails in the fully saturated case. The two-weight bound uses actual ownership deficits and classifies atom types by the number of low-owner physical pairs, not solely the total number of candidate events. Hardy's general 3r result remains stronger for uniform k>=9 when r=3; this reaches the next rung under an explicit local assumption. No general #151 result or unconditional eight-clique three-owner claim.
