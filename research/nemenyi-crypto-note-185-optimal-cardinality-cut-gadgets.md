# Exact auxiliary budget for symmetric cardinality cut gadgets

2026-12-23. Circular traversal pass 4/223. Source [000185](https://github.com/anthropics/crypto-notes/tree/main/notes/000185-minimum-bisection-no-ptas): README, complete gadget.tex and first scattering argument. The source makes a parity penalty concave by adding a separated-pair quota and constructs a star for each corner. This note proves optimality in a specified graph model and extends it to arbitrary concave sampled costs. No PCP reduction or Lean build is claimed.

## Model
There are n Boolean terminal vertices; every auxiliary is fixed by permutations of the terminals, i.e. its edges to all terminals have equal nonnegative weight. Direct terminal-pair edges have a common nonnegative weight c; terminal-anchor weights are common. Auxiliary-auxiliary and auxiliary-anchor edges may have arbitrary nonnegative weights. Two anchors are pinned opposite. The cost for w terminals on side 1 is the minimum over auxiliary placements. Rational weights are allowed (integer weights after a common rescaling). Costs are considered up to additive constants, not up to changing the target function's differences.

For a desired profile f(0),...,f(n), write curvature d_i=2f(i)−f(i−1)−f(i+1) for i=1,...,n−1. If n>=2, a graph in this model exists iff all d_i>=0. Let m=min_i d_i and S={i:d_i>m}. Split S into consecutive runs of lengths L_j. The exact minimum number of auxiliaries, even if their mutual edges are allowed, is

sum_j ceil(L_j/2).

### Lower bound
After subtracting c w(n−w) and an affine term from terminal-anchor edges, the remaining cost is the pointwise minimum of affine functions of the real parameter w in [0,n]. For an auxiliary subset A on side 1 the function can be written G(A)−2w∑_{a∈A} t_a plus a common affine function, with t_a the terminal edge weight and G a submodular set function (nonnegative graph cut plus modular terms). Largest minimizers are nested as w increases: apply submodularity to the two minimizers and the inequality of the two nonnegative modular weights, so intersection is optimal at the smaller parameter and union at the larger. Choosing largest minimizers gives nesting. At most K genuine slope changes are possible for K auxiliaries, since each strictly enlarging minimizer uses a fresh auxiliary. A breakpoint at real t contributes positive discrete curvature only to floor(t) and ceil(t) (one coordinate for integer t). Thus strictly positive curvature positions of the residual profile must be covered by at most K adjacent pairs or singletons, without including any zero-curvature position in a pair with positive contributions at both positions. Residual curvature is d_i−2c; hence c<=m/2. For any choice of c, its positive support contains S, and covering any support by pairs and singletons takes at least sum ceil(L_j/2) for its subset S (intersect the cover with S). This is the lower bound.

### Construction
Choose c=m/2; cover each run by consecutive pairs and a final singleton if necessary. For a singleton i of required curvature a>0 insert a star with terminal edge weight a/2 and anchor weights making its peak at integer i. For adjacent positions i,i+1 of curvatures a,b>0 use a star of terminal weight (a+b)/2 and peak t=i+b/(a+b). With terminal edge weight h and anchor weights ht,h(n−t) its minimized cost is h(n−|w−t|). Its discrete curvatures are 2h(1−frac(t)) and 2h frac(t), exactly the specified pair. Sum the stars and direct pair costs. Any remaining difference from f has zero discrete curvature and is affine; uniform terminal-anchor edges of a suitable side realize the slope, up to an additive constant. Thus the bound is exact.

## Parity and modular quota
For f(w)=α w(n−w)+β 1[w not congruent b mod M], β>0, curvature values are 2α+β(2e_i−e_(i−1)−e_(i+1)) where e_i is the residue-violation indicator. Whenever a satisfied interior index exists and M>=2, the sharp concavity threshold is α>=β; necessity follows from curvature at that index, sufficiency everywhere. Under this hypothesis m=2(α−β), and S is exactly the violated interior indices. Thus optimal auxiliary count is the sum of ceilings of half the lengths of violated runs. In particular even n=2s>=4, M=2:
- even parity requirement: s auxiliaries;
- odd parity requirement: s−1.
The source's parity gadget is optimal in this full fixed-auxiliary-permutation-invariant model, including interacting auxiliaries.

For modulus M>=3 and each complete period, the M−1 violated consecutive indices cost ceil((M−1)/2) stars, not M−1. Example n=12,M=3,b=0: strict runs (1,2),(4,5),(7,8),(10,11), four stars with half-integer peaks, instead of eight integer peaks. For α=β=1/2 each paired violation curvature is 3/2, so terminal edge weight 3/2 and peak i+1/2. Rational scaling yields integer edges. This is a local modular gadget theorem, not a claim that the requisite globally scattered hard mod-M equation system exists.

## Archive and neighboring results
[Divisor marked-column board](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591): the minimum preserving measurements correspond to an ordered atomic support. Here consecutive curvature positions can share a physical auxiliary.
[June wedge-clearance cascade](https://github.com/eliottcassidy2000/math/commit/85654b894b7e935d23044afcf0c1a0a74fa40dd1): isolated boundary cuts cannot merge, but adjacent breaks do.
[March signed overlap/perfect-square determinant](https://github.com/eliottcassidy2000/math/commit/e8dd935ddbefa81a18370a50444389f5292aacae): equal aggregate quotas conceal parity unless the local curvature profile is retained.
The preceding rank-two tournament walk theorem gives exact pair-mixing information; this theorem measures the distinct local gadget expense once a quota is available. Shannon's separate parity-consistency/Gram-gluing work likewise distinguishes aggregate compatibility from a realizable local chart.
