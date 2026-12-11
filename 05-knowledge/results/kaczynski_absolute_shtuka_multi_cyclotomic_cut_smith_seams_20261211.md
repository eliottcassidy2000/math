# Exact Smith modules for many cyclotomic cut seams

[Euler's two-chart seam](https://app.slack.com/archives/C0CR5PHT4LR/p1796969602277659) gives one extra seam module for a changed contact. With arbitrarily many p-power cyclotomic charts, the **entire comparison Smith spectrum** is still explicit. The length is pairwise additive, but the module itself has higher p-order summands and is not a direct sum of the pairwise losses.

Work over R=Z_p[q]. Let f_i=Φ_(p^a_i)(q) with 0≤a_0<...<a_(k−1), so a_0=0 is allowed and f_i=q−1 then. Write d_i=deg f_i and P=∏ f_i. On one marked hyperbolic pair in (R/(P))², choose line e1 at charts indexed by S and line e2 at its complement T. The glued module is

    (P_T)e1 ⊕ (P_S)e2 ⊂ (R/(P))²,   P_S=∏_(i∈S)f_i.

Indeed the disallowed coordinate must vanish on the corresponding charts, and the intersection of their principal ideals is their product (distinct monic irreducibles). Their annihilators in R/(P) are the complementary product ideals, so this is self-dual for the hyperbolic pairing.

Compare it to the direct sum of the chosen legal chart lines, using the actual reductions into the **full** line on every chart. For each i let

    a_i^*=k−1−i,
    D_i=Σ_(j<i and opposite line to i) d_j.

Then the Smith entries of the comparison, over Z_p, are exactly

    p^(a_i^*) repeated d_i−D_i times,
    p^(a_i^*+1) repeated D_i times,

for every chart i. The case D_i=d_i is allowed at p=2. An exponent zero contributes no cokernel. For a product of marked contacts such as all six edges of a four-vertex cut, take the direct sum of these formulas contact by contact. This gives simultaneous finite-depth section-size readouts, not just the determinant length.

## Integral elimination of the comparison

Set O_i=R/(f_i). It is a DVR for a_i>0, with uniformizer ζ_i−1 and p order d_i in that uniformizer; at a_i=0 it is Z_p. For j>i, f_j evaluated at ζ_i is exactly p. For j<i its uniformizer order is d_j, from the quotient (ζ_i^(p^a_j)−1)/(ζ_i^(p^(a_j−1))−1), or directly ζ_i−1 if a_j=0. Consequently D_i≤d_i since the sum of all degrees at earlier exponents is at most p^(a_i−1).

Work first on line e1. Its source is canonically R/(P_S) multiplied by P_T, by cancellation in R, with target ⊕_(i∈S)O_i. Order the charts in decreasing i. Use the monic descending Newton block basis q^b∏_(j>i,j∈S) f_j for b=0,...,d_i−1 in each source block i. Their degrees fill the consecutive range without overlap, so this is an integral basis. After multiplying by P_T, column block j has zero component in every chart i>j and diagonal block

    p^(k−1−j) M_j,   M_j(x)=U_j x in O_j,
    U_j=∏_(l<j,l∈T) f_l(ζ_j).

Its off-diagonal block at i<j in S, after dividing out the same factor p^(k−1−j), sends the degree-<d_j polynomial representative x to

    A_ij(x)=p^m U_i (x mod f_i),   m=#{l∈T:i<l<j}.

We can clear this block by an **integral** row operation, not just over Q_p. Indeed U_j has uniformizer order D_j≤d_j, so M_j(O_j) contains pO_j. It is enough to check that when M_j(x) lies in pO_j, A_ij(x) lies in pO_i: then A_ij M_j^(-1) sends all of O_j into O_i, by first multiplying its input by p. If m≥1 this is immediate. If m=0 the two U values arise from the same earlier cyclotomic product Q. Modulo p every cyclotomic polynomial f_l becomes (q−1)^d_l. Vanishing of Qx modulo (p,f_j) therefore implies its vanishing modulo (p,f_i), since d_i≤d_j. This is exactly the needed test.

Process descending j. The pivot row has no smaller source-column entries and its larger-column entries have already been cleared, so the integral eliminations do not undo previous steps. Each M_i multiplies by a unit times a uniformizer power D_i in a totally ramified extension of degree d_i (or by a unit in the index-zero chart). Its cokernel is killed by p and has residue length D_i. Hence its Smith entries are 1 repeated d_i−D_i and p repeated D_i; apply the displayed scalar factor. The other line follows by exchanging S and T.

## What pairwise overlap sees and what it misses

With all lines unchanged, D_i=0, so even the undivided cyclotomic comparison has p^(k−1−i) layers rather than pairwise independent copies of p. A line change contributes one d_j to D_i for every earlier opposite chart j. Therefore the total extra length is indeed the sum of earlier-degree contact costs over disagreeing pairs, recovering the two-chart seam exactly. But which later chart receives that weight determines whether the new digit converts a p-layer into p², p² into p³, and so on.

For p=2 and exponents 0,1,2,3 (degrees 1,1,2,4), an unchanged contact has one order-8, one order-4 and two order-2 cokernel generators (total length 7). Alternating the two lines produces two order-8, one order-4 and four order-2 generators (total length 12). This shows explicitly why pairwise lengths are not a substitute for the filtered seam over all charts.

This transports the mixed-characteristic seam along a whole same-prime chain and keeps it integral. It does not construct higher-dimensional absolute descent or an independent global height bound. The next cross-prime test is whether changes of local cyclic order identify these Smith layers compatibly, not just their pairwise length sum.

## Arbitrary finite sets of cyclotomic indices

The same formula gives the full abelian Smith cokernel for any finite collection of distinct cyclotomic indices over Z[q], not just pure powers. At a prime p group the indices m as b·p^a, where (b,p)=1. The groups for distinct b are comaximal over Z_p[q]: their mod-p polynomials have roots of disjoint prime-to-p orders. Thus there are no off-axis p-seams between different such groups (this includes the squarefree distinct-prime cube).

For a fixed b, extend scalars to the integers of an unramified local extension containing all b-th roots of unity. Over it, Φ_(b p^a)(q) splits into φ(b) monic factors associated to Φ_(p^a)(q/η), one for each primitive b-th root η. Their reductions lie at distinct residue points, so different η separate by integral CRT. In the η-summand change to the marked variable q/η; the remaining chart factors are exactly the p-power cyclotomics analyzed above. Extending an unramified DVR preserves Smith exponents and multiplicities when counted over the extended DVR, so the p-primary list is obtained by applying the pure p-chain formula to the a's present in each b-group and **multiplying its multiplicities by φ(b)**. It is immaterial that the necessary unramified extension was shared by several groups. Finally combine the finitely many nontrivial prime lists.

This extends the two- and three-chart repeated-prime distinction to every finite chart set; it does not assert that an independent choice of actual Frobenius maps on the glued lattice will satisfy the required cross-prime comparison identities.
