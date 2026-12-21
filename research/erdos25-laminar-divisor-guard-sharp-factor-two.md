# Erdős #25: the sharp factor-two guard budget on a laminar core

**Scope:** a packing/certificate theorem and a countable-union extension of the [laminar case](../05-knowledge/results/erdos25_laminar_core_erdos_20261210.md), not a solution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). It gives a laminar counterpart to the [bounded marked-overlap guard budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-marked-overlaps-quantitative-divisor-covers.md). The resource charged here is the sum of reciprocal guard periods, not the mass of their union.

Write each row modulus as m_i=d_i q_i, with pairwise coprime q_i and all q_i coprime to every d_j in the family. Let C_i be its residue cylinder on the core d_i, and suppose the C_i are laminar (equal cylinders are grouped). Write U for the union of the full row cylinders and u for its Haar mass. A divisor guard is a congruence cylinder containing a whole row cylinder, with period dividing that row's period. A bank must give every row at least one such guard; it does not just cover each row by arbitrary pieces.

**Theorem.** Even for countably many rows, there is a bank of cost at most 2u. The constant 2 cannot be lowered for this observation model, already for finite one-prime core trees with unique prime private factors. Consequently at most 2uX integers through X can be removed by the family's delayed rules. The last inequality is an upper bound, not a claim that the factor 2 is sharp for integer counts.

## The finite tree calculation

At a core node, write w for its sum of private reciprocals. Its own row hit probability p satisfies p≥1−e^(−w), by independent private phases. Let v be the conditional mass of its child unions, using the fact that the child cylinders are disjoint. Then the full conditional hit probability is at least 1−e^(−w)(1−v).

By induction the cost of all child banks, in conditional units at this node, is at most 2v. Either buy this core guard for 1, or buy its rows and its child banks for at most w+2v. Thus it suffices to show
```
min(1,w+2v) <= 2[1−e^(−w)(1−v)]  (w≥0, 0≤v≤1).
```
For w≥1 the right side is at least 2(1−1/e)>1. For 0≤w≤1 both branches reduce to the crossing v=(1−w)/2: below it the left-minus-right difference is nondecreasing in v, and above it the difference is nonincreasing. At the crossing the inequality is 1+w≤e^w. This proves the induction, including leaves and roots (sum disjoint root costs in absolute units).

For an infinite family, apply this to growing finite collections. A given row has only finitely many possible divisors and one guard residue per divisor. A diagonal subsequence of the finite banks therefore stabilizes inclusion for every candidate guard, and a fixed row is still covered in the limit. Each finite set of selected limit guards has cost at most 2u; take the supremum. An activated integer belonging to a row protected by period g is at least g, and a single residue of period g contributes at most X/g such integers. This gives the stated uniform activated bound.

## Sharpness: near-half Haar mass with cost one

Fix a large prime P and build a finite rooted P-adic cylinder tree in which every internal node retains exactly P−1 of its P children. Include its root, of period 1, and use one fresh private prime per row, never P, with no private prime used twice. At every internal node choose its finite private list to have total reciprocal weight at least 1/P, arbitrarily near 1/P, and each prime arbitrarily large. At every leaf do the same with total weight at least 1, near 1. This is possible by divergence of the prime reciprocal sum and using successive disjoint finite lists.

In this construction a guard that contains a private prime in its period can cover at most its own row. Replacing such a guard by the row never increases cost. Every other allowed guard is a P-adic ancestor, and every ancestor of a used node is in the tree. In conditional units the exact optimal cost at a node is therefore the minimum of 1 and its own row price plus its conditional child cost. The leaf costs are 1. By induction the internal costs are also 1, since 1/P+(P−1)/P=1. The cost at the root is exactly 1, with no assumption about what an algorithm buys.

For fixed P and depth, take the private prime lists so that each conditional avoidance tends to e^(−1/P) internally and e^(−1) at the leaves. This follows from the reciprocal sums and a uniformly vanishing largest summand. If a=1/P, the resulting level update is
```
u' = 1−e^(−a) + (1−a)e^(−a) u.
```
As depth grows, u tends to (1−e^(−a))/(1−(1−a)e^(−a)). This tends to 1/2 as P grows. Thus cost divided by Haar mass tends to 2. Nesting the whole construction inside one smaller core cylinder scales both quantities equally; the cost ratio can approach 2 even at arbitrarily small mass.

## Countably many laminar families: a tail transfer

The setup permits a countable union of these families, with no CRT independence **between** families, if the sum of their Haar-union masses u_j is finite. The tail of the family list has uniform activated count at most 2X times the tail of Σu_j, using the theorem. For each retained family, its finite-prefix approximation in natural density follows from the laminar stopping proof linked above. Equivalently, stop on cumulative private weight H: nonstopped rows cost at most H, stopped core guards cost at most 1, and replacing the stopped subtrees by guards adds at most e^(−H) Haar mass. A summable guard bank itself has activated natural density equal to its Haar union by finite approximation with the uniform reciprocal-cost bound. Thus finitely many retained families admit finite periodic approximations from above (with vanishing activated tail error) and below. Let the cutoff on families increase. The full activated union, and hence its complement, has natural density equal to its profinite Haar value.

This avoids assuming that countable unions preserve upper natural density, or that knowing the natural density of each family alone controls intersections. It also separates the guard budget from the threshold proof's earlier flat remaining-weight budget. The missing step for unrestricted #25 is choosing such low-cost guards when genuinely crossing core cylinders cannot be split into a summable list of laminar families.
