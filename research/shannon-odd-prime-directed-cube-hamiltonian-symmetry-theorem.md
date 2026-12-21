# No coordinate permutation can stabilize a Hamilton cycle of the odd-prime directed p-cube

The [Paley27 minority cube census](./shannon-paley27-minority-ternary-cube-hamiltonian-translation-orbits.md) has 462 translation orbits. In fact the full directed cube symmetry group has exactly 77 orbits: 68 of size162 and nine of size54. This follows from a more general theorem, without enumerating any new cycles.

Let p be an odd prime, and D be the directed Cartesian product of p copies of the directed p-cycle, vertex set F_p^p, arcs x→x+e_j. Then every automorphism stabilizing an oriented Hamilton cycle is a translation. In particular the permutation group S_p acts freely on the translation-orbit set of Hamilton cycles. The same conclusion holds for the directed d-cube with d<p, still over F_p, and d>=1.

## Proof

The full automorphism group is T⋊S_p, T the translation group F_p^p. One elementary proof: after translating an automorphism to fix 0, its action on the outgoing directions permutes e_j. The directed p-cycle through any specified arc is unique: p positive generator steps can return only if all use the same generator. Therefore fixing one arc fixes that entire axis. For two distinct outgoing neighbors x+e_i,x+e_j the common out-neighbor is unique, x+e_i+e_j. Induct on the sum of the canonical coordinate digits, using this square to recover all mixed points after the pure axes. This shows that the chosen direction permutation determines the whole map.

The stabilizer of an oriented Hamilton cycle embeds into its cyclic rotation group of order p^p. Thus every element of the stabilizer has p-power order. The permutation part of an affine automorphism is therefore either the identity or a p-cycle (the latter cannot occur at d<p).

Assume there is a p-cycle permutation P, and write the map g(x)=Px+w. The trace coordinate h(x)=sum x_i increases by 1 at every directed step. The affine map changes h by c=sum w_i. But g^p is translation by c(1,...,1), hence g has order at most p². If it stabilizes the Hamilton cycle, it rotates it by a multiple of p^(p-2), which is divisible by p at every odd prime. Therefore it preserves h, and c=0. The image of I-P is precisely the trace-zero hyperplane (kernel spanned by the diagonal, rank p-1). Since w has trace zero, g has a fixed vertex. No nonidentity rotation of a Hamilton cycle has a fixed vertex. Contradiction. Thus every stabilizer is contained in T; its order is at most p because T has exponent p and stabilizers are cyclic.

Consequently no nonidentity element of S_p stabilizes a translation orbit: if it did, some translation composed with it would stabilize the corresponding cycle. This proves freeness.

## Paley27 corollary and finite check

At p=3 the full group has size 27×6=162. The previous census gives 11,016 cycles with trivial translation stabilizer and 486 with an order-three line stabilizer. They therefore form 11016/162=68 free full-group orbits and 486/54=9 shorter orbits, total77. The 54 sheet-line cycles become one short full-group orbit; the 432 coordinate-difference-line cycles become eight. The precise coincidence of 77 with a prior Golay triple-error orbit count is numerical unless a connecting action is established.

A direct enumeration of all 162 affine transformations on all 11,502 Hamilton successor permutations independently returned exactly this orbit table: every one of the 81 affine transpositions and 54 affine 3-cycles fixes zero cycles. The proof explains why this occurs without relying on that finite census.

## The binary exception

For p=2,d=2, the map g(x1,x2)=(x2+1,x1) has linear part swapping the two axes and order4. Its orbit from (0,0) is (0,0)→(1,0)→(1,1)→(0,1)→(0,0), a Hamilton cycle. The step rotation no longer preserves trace modulo2: the divisibility argument fails at p=2 because p^(p-2)=1. This makes the odd prime transition structural, rather than a pattern inferred from the number 27.

Archive connections: the odd-cycle Moore dictionary, the directed Pythagorean ternary tree's generator labels, and the Heisenberg orbit versus actual marked action comparison. The trace clocks and fixed-point obstruction are exact here. The result concerns directed Cartesian cubes, not the Hamiltonian-path spectrum of full tournaments or the original Moore graph existence problem.
