# Exact worst effective resistance after Moore graph edge deletions

Second pass on [note 215](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks), using its least-energy orientation idea. Conditional on a degree-d diameter-two Moore graph G (d≥2), put N=d²+1. Delete any t<d edges. The maximum possible effective resistance of a surviving unit edge, over all deletion choices and edges, is EXACTLY

R_max(t) = [2d²−t(d+1)]/[N(d−t)].

It is attained by deleting t edges of a single vertex star, then measuring any other edge of that star. Thus on a hypothetical degree-57 graph, the uniform-resistor criterion R≤1/27 in the source holds for EVERY deletion set through t=5, and breaks sharply at t=6 (star). At t=5 the max resistance is 0.03673372781, at t=6 it is 0.03710407240. This is a limitation of the uniform resistance argument, not a failure of actual modulo-27 orientability or of weighted-resistance certificates.

Proof. The Moore adjacency matrix A satisfies A²+A=(d−1)I+J. On the zero-sum space the Laplacian L=dI−A has inverse ( (d+1)I+A )/N. Write b_e for the incidence column of a directed edge, and C_ef=b_e^T L⁻¹ b_f. Diagonal entries R=2d/N. Distinct incident edges have |C_ef|=(d−1)/N=c because their nonshared endpoints are nonadjacent. Distinct disjoint edges have |C_ef|≤1/N: there cannot be two cross edges since they would give a triangle or square. In particular all off-diagonal magnitudes are ≤c.

For the t deleted edge columns collected in B_D, the Gram C_D=B_D^T L⁻¹ B_D has largest eigenvalue at most R+(t−1)c<1, as its gap from 1 is (d−1)(d−t)/N. This proves that L−B_D B_D^T remains positive on the zero-sum space and the residual graph connected. The inverse rank-update identity gives for a surviving edge e

R'_e=R+C_(e,D)(I−C_D)⁻¹C_(D,e) ≤ R+t c²/[1−R−(t−1)c].

Substitute R and c to obtain the formula. For the star choose all its incidence columns oriented away from their shared endpoint, including the surviving edge. Then C_D has constant offdiagonal c and C_(D,e)=c·1, so both bounds are equalities. At d>2 any nonincident deleted edge of e gives strict inequality, because 1/N<c. Equality also requires each pair of deleted edges incident; a pairwise intersecting set of edges in a triangle-free simple graph is a star. Thus all maximizing configurations for t≥2,d>2 are common stars (t=1: incident pair).

For the least-energy orientation argument: allowed outflows form the zero-sum lattice with specified congruences mod 2m and parity fixed by degrees, where m is odd. Pick one minimizing energy. A 2m edge-end transfer lowers energy whenever unit current exceeds 1 and the edge effective resistance is ≤1/m. Hence all currents are in [−1,1]; cycle rounding produces integral ±1 since the required outflows have degree parity. Therefore for d=57,m=27, every t≤5 deletion set admits uniform-resistor certification. Parmenides' tree-packing approach reaches far beyond this and retains named capacity instead of uniform resistance; both are conditional on existence.

Three archive roots:
- [Parity two-carry Moore matchings](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/moore57-balanced-matchings-two-carry-parity-gate.md): distinguishes same-node and disjoint-edge marks.
- [Tree-packing local deletion fence](https://github.com/eliottcassidy2000/abstract-structures/blob/5639ec7c8d3965f3d19b1850dacaa7133af52990/frontier/moore57-28-tree-packing-local-deletion-fence.md): worst equal-resistor star has a different sharp threshold from actual packing.
- [Degree-four alternating rank walks](https://github.com/eliottcassidy2000/math/commit/139a8f96fb745aa9f2ec88f7963d965cc5e2108c): exact spectral control using named rank updates.
- [Parmenides' break-divisor witness census](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3e8f78efc0a2b4994204ad61792b7d3da18ac6/frontier/moore57-break-divisor-deletion-dictionary.md) retains actual internal edges, the structural distinction that the uniform outer resistance loses.

This theorem does not imply existence or nonexistence of a degree-57 Moore graph.
