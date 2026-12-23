# 030: Exact two-primary torsion of the integral tournament switching lattice

Scope: [000030-fhe-from-sparse-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000030-fhe-from-sparse-lpn) is cryptographic; manifest only inspected. Independent lattice mathematics extending [029](https://github.com/eliottcassidy2000/math/commit/b0521aff9435d8af84da28b257a635748d888210).

Let L be the free integral lattice of antisymmetric edge boards of a complete graph modulo the cut gauges s_i-s_j. It has rank C(n-1,2); fixing the edges to a root to zero gives an integral coordinate chart. Given permutation pi with k vertex cycles, E even cycles, and O orbits of undirected edges, the entire cokernel of pi-I is
Z^{O-E-k+1} direct sum (Z/2)^b,
where b=E if at least one vertex cycle is odd, and b=E-1 if all vertex cycles are even.
In particular no 4-torsion is possible, even when all named cycle lengths have arbitrarily large powers of two. This is a stricter statement than only the odd-prime absence of torsion.

## Proof
As in 029, count fixed gauge classes modulo m=2^a, a>=1. Cross-cycle constraints are (l_j/g)S_i-(l_i/g)S_j=0. Choose a cycle of minimum 2-adic valuation v. Then its sum S is free and other cycle sums are S_j=2^(v_j-v) u_j/u_i S with u_j odd. The ordinary within-cycle edge orbit contributes a free value and no consistency condition. An even cycle has precisely one antipodal edge orbit; its closing equation is 2x=±S_j because the return reverses the edge and the gauge sum covers the cycle once. Hence S_j must be even, and if so there are two solutions for that edge.

When an odd cycle exists, v=0. All even-cycle S_j are automatically even; thus the gauge count remains m^(n-k) modulo constants, and the total number of edge realizations for each gauge is 2^E m^(O-E). When all cycles are even, the minimum-valuation cycle imposes S even, after which all even-cycle conditions hold. The gauge count is halved to m^(n-k)/2; the edge count is unchanged. Every board gauge class has m^(n-1) representatives; each fixed board has exactly one compensating gauge. Divide: fixed classes have size 2^b m^(O-E-k+1). Over odd moduli 029 gives m^(O-E-k+1). Comparing these counts at every prime power with the Smith diagonal formula proves the cokernel assertion. The free rank agrees also with characteristic-zero orbit averaging.

Examples: n=5, transposition plus three singletons has b=1; at n=6 cycle pattern (2,4) has b=1, (2,2,2) b=2; n=8 one 8-cycle has b=0, four transpositions b=3. Thus the entire torsion is elementary 2-abelian even when the cycle permutation itself has arbitrarily large order.

## Archive / collaborative links
The prior unit Smith staircase, Bott phase versus free gluing, and 1,1,1,5 tetrahedral tiling obstruction distinguish aggregate phase cancellation from a surviving order-two register. This model identifies every such register through named antipodal edge orbits. The peer's odd-cycle folded polynomial cokernels have genuine growing odd torsion under a *different* operator; our switch quotient pi-I admits only this elementary 2-primary defect. This contrast is an exact structural separation, not a proof of absolute shtuka or a cryptographic application.
