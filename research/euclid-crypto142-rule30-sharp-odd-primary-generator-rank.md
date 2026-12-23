# Sharp odd-prime generator budget: two graph vertices per local torsion direction (142)

Manifest only: 000142-four-sphere-recognition-undecidable, tree 833171c45fc60849adace9cb3ae2bd8d61f95bac. Independent public graph topology/arithmetic, not a sphere-recognition theorem. [141](https://github.com/eliottcassidy2000/math/commit/98524301b1ffab917905c06dae5b4249df9fff7b) classified odd torsion at low rank. Here prove the all-rank sharp inequality:
 for EVERY odd prime p and EVERY pruned Rule30 quotient graph of rank v,
 dim_Fp(K(G)/pK(G)) <= floor(v/2).
For every p and every v the bound is attainable by actual pruned prefix masks (possibly much larger ambient width), so this is an exact local generator tariff, not a heuristic from small-rank cases.

## Two-terminal relation and invisible modes
View each original labeled edge as the terminal pair of its descendant network. A remaining refinement step is either a parallel pair of child networks, or two such parallel pairs in series. The children of a node have equal remaining depth. A loop birth at any level yields a separate network whose two terminals will ultimately be identified; different loop networks form a wedge sum. Give every leaf unit conductance over F_p.

For any two-terminal module N, ground one terminal, write V for terminal voltage difference and J for current through it. Its possible (V,J) form a one-dimensional relation: finite conductance c with J=cV (including c=0, horizontal), or vertical V=0 with arbitrary J. For any feasible boundary pair, the space of interior solutions is an affine space of dimension b, the invisible mode count. This is immediate at a leaf and preserved by the following elementary composition rules:
- parallel: same V, currents add. Hidden dimensions add, plus ONE exactly if both children are vertical (currents can cancel freely).
- series: same J, voltages add. Hidden dimensions add, plus ONE exactly if both children are horizontal (voltages can cancel freely).
Otherwise the split of a fixed feasible boundary pair is unique. In both operations the boundary line is obtained by solving these equations; finite nonzero conductances add in parallel, their reciprocals add in series.

Let r be the number of internal vertices of the open two-terminal network. Put slack D=r-2b. Prove inductively:
 (i) D>=0;
 (ii) horizontal relation implies D>=1;
 (iii) vertical relation implies D>=2;
 (iv) D=0 implies the ordinary nonzero pure-parallel conductance 2^depth.
At a leaf all are immediate (D=0,c=1).

At a parallel combination no vertex is added. If both children vertical, extra hidden dimension one reduces sum of slacks by two, but each had slack>=2, so resulting vertical slack>=2. If exactly one vertical, it remains vertical with no extra mode, hence also >=2. Otherwise slacks add. A horizontal cancellation is impossible if both children's slacks zero: their equal-depth canonical pure-parallel conductances agree and double nontrivially because p odd. Thus cancellation implies slack>=1. Zero total slack forces both pure-parallel and the doubled pure-parallel conductance, proving all clauses.

At a series combination of the two parallel halves of a two-pair step, one new midpoint vertex is added. If both children horizontal, one new hidden mode appears; total slack is D1+D2-1>=1, and relation horizontal. If precisely one horizontal, no extra mode, relation horizontal. Otherwise no extra mode, slack D1+D2+1>=1. A vertical outcome needs total inverse conductance zero: if both halves had zero slack, their equal-depth nonzero pure-parallel conductances are identical, so their inverses add nontrivially at odd p. Thus any vertical outcome has at least one positive old slack and new slack>=2. Clause (iv) is vacuous at such a series node. The induction closes, including resonances where a Schur complement is undefined. Equal remaining depth is essential for the zero-slack comparison.

Now identify the two terminals to the original loop vertex and ground it. The allowable boundary voltage is V=0. For a nonvertical relation current is then uniquely zero, giving b harmonic modes. For a vertical relation one additional arbitrary current is allowed: the two terminal fluxes cancel at their common vertex. Thus grounded Laplacian nullity is b+I(vertical). By (i),(iii), this is <=floor(r/2). Sum over loop modules (the graph wedge has reduced Laplacian block diagonal) to get the stated bound.

## Sharpness at every odd prime
For a chosen p odd choose an exponent a>=3 divisible by ord_p(2). The rank-two Mersenne module from 141 has odd cyclic group C_(2^a-1), hence exactly one p-primary generator. Wedge floor(v/2) disjoint such modules at non-sibling root addresses and, for odd v, one pure dyadic rank-one module. Padding to align depths by pure parallel doublings does not affect odd-primary generator count. The resulting actual pruned mask attains floor(v/2). This is sharp for p=3 even though the rank-two full odd group is Mersenne (C15 suffices); exact C3 requires another rank, as distinguished earlier.

## Checks and roots
Exhaustive all 65,536 width-16 masks and 5,000 seeded masks each at widths32,64,128, checking grounded Laplacian nullities mod3,5,7, agree with the bound. The proof above accounts for every resonance, not only regular effective conductances or a numerical determinant.

Roots: [equal-area series-parallel seam module](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/seam-graphs/equal-area-series-parallel-module-and-factorial-grid.md) prices series/parallel substitutions; [Fermat three-sector carry split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md) separates the genuinely extra hidden layer from ordinary transport; [Riemann-sphere two-pole jumps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/riemann-sphere-two-pole-jump-residue-laplacian.md) uses an exact boundary relation and pole restrictions. Here the projective pair (V,J) behaves like a literal local two-leg relation with invisible kernel, and the common depth creates a rigidity theorem. This is a concrete finite toy model, not an absolute shtuka construction or a solution of Chan–Pak, Collatz, Moore or stationary-center Rule30.
