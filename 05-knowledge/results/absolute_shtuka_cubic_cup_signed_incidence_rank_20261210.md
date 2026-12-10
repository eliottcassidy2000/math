# Exact signed incidence for rational cubic cup products

December 10, 2026. Strengthens [cubic cup support tournaments](absolute_shtuka_cubic_cup_support_tournaments_20261210.md): retain the two nonzero cubic values, and the rank of the span of all pair cups is given by a signed graph formula. These are on the finite/rational source, not on the Habiro chart.

Let \(L=(l_{ij})\) be any \(n\times n\) matrix over \(\mathbf F_3\) with zero diagonal. There exist primes \(p_i\equiv1\bmod9\), with \(3\) a cube at each, and chosen prime ideals \(\mathfrak p_i\mid p_i\) in \(K=\mathbf Q(\zeta_3)\), such that
\[
                (p_i/\mathfrak p_j)_3=\zeta_3^{l_{ij}}\quad(i\ne j).
\]
Here \((\cdot/\mathfrak p)_3\) denotes the cubic residue symbol using the specified image of \(\zeta_3\) in the residue field. In particular this replaces zero/nonzero adjacency by completely prescribed signed entries.

## Exact Frobenius rather than a rational conjugacy class

Use the same two independent rank-\((m+1)\) cyclotomic and Kummer composita over \(K\), with complex conjugation even on the former and odd on the latter. Work with Chebotarev **over \(K\)**, whose Galois group for their compositum is abelian. Once the primes \(\mathfrak p_i\) over the \(m\) old conductors have been fixed, choose a Frobenius element exactly, not just its rational conjugacy class. For the cyclotomic coordinates this specifies the exact values of the oriented characters at the new conductor, and for the Kummer coordinates it specifies the exact cubic residues of the old primes at the chosen new prime ideal. Both coordinates controlling three and nine are zero, as before. The chosen element has prime-ideal density \(3^{-(2m+2)}\). The degree-two primes of \(K\) have density zero among prime ideals ordered by norm, so there are infinitely many degree-one choices. The rational prime below a choice is the next conductor, and its chosen ideal fixes the orientation of its character. This completes the induction with the full values.

## Normalize local coordinates and read the matrix

Let \(\chi_j\) be the cyclic cubic character at \(p_j\), oriented by the chosen cubic residue symbol. At \(p_i\) let \(u_i\) be the unramified character with arithmetic Frobenius value \(1\); use \(\mathrm{res}_{p_i}(\chi_i)\smile u_i\) as basis of the one-dimensional local degree-two group. Since \(\chi_j\) is unramified there with value \(l_{ij}\), the restriction column of \(\chi_i\smile\chi_j\), \(i<j\), in these coordinates is
\[
                      l_{ij}e_i-l_{ji}e_j.
\]
All other places see zero, as in the preceding note. The restriction map is injective on the cup span by restriction to \(K\) and the Brauer–Hasse–Noether injection. Thus the signed incidence matrix computes the actual rational cup rank, not merely an upper bound on it. Every cyclic Bockstein still vanishes because each character lifts to order nine.

Draw an undirected edge \(ij\) if both \(l_{ij},l_{ji}\) are nonzero and give its orientation \(i\to j\) the ratio \(l_{ij}/l_{ji}\). Mark vertex \(i\) pinned if some column is a nonzero multiple of \(e_i\), that is, if \(l_{ij}\ne0\) and \(l_{ji}=0\) for some \(j\). A connected component of the undirected graph is balanced if all oriented gain products around its cycles are one, using reciprocal gains on reverse traversals. An isolated unpinned vertex counts as balanced.

**Exact rank formula.** The cup span has dimension \(n\) minus the number of balanced unpinned components. Indeed, a relation among the local rows satisfies \(l_{ij}z_i=l_{ji}z_j\) on each double edge and \(z_i=0\) on each pin. Propagating a starting scalar along a spanning tree shows that each unpinned component has one scalar degree of freedom if balanced and none otherwise. A pin kills the whole component. This is an exact rational arithmetic incarnation of the signed cycle test.

In particular, for a tournament support each outgoing vertex is pinned and there are no double edges. The rational mixed-cup dimension is therefore \(n\) if the tournament has no sink and \(n-1\) if it has a sink. Fully reciprocal three-vertex support has rank two when the three gains multiply to one and rank three otherwise: the unmarked support can be identical with two different rational cup ranks. This does not decide whether the marks survive analytic pullback.
