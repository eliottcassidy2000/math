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

## The random-conductor nullity law

Run the prime-ideal selection in iterated Chebotarev limits: at every attachment, with previous choices fixed, sample the next eligible degree-one prime ideal up to a growing bound before moving to the outer limits. Conditional on the two split requirements, every exact pattern on the \(2m\) new entries is equally likely. Thus the induced weighted board has independent uniform off-diagonal entries in \(\mathbf F_3\). This is an iterated conductor law, not a statement about simultaneous bounded-conductor boxes.

Let \(D\) be the deficiency of the global cup rank in this model. For one nonzero left-kernel vector with \(k\) nonzero coordinates, every unordered pair meeting its support imposes one nontrivial linear equation on its two independently sampled entries. The equations use disjoint entry pairs. Counting the \(2^k\binom nk\) vectors of that support size gives the exact identity
\[
 \mathbf E(3^D-1)=
 \sum_{k=1}^n \binom nk\,2^k\,3^{-k(n-k)-\binom{k}{2}} .
\]
Consequently
\[
 \Pr(D>0)=n\,3^{-(n-1)}+O(n^2 3^{-2n+3}) \qquad(n\to\infty).
\]
For the upper bound, a nonzero left kernel contains at least two nonzero vectors, so use the expectation divided by two. The \(k\ge2\) terms are dominated in aggregate by the \(k=2\) scale: up to \(k=n/2\), the successive exponent increments \(n-k-1\) are at least \(n/2-1\), outweighing the ratio of combinatorial factors; above \(n/2\) the exponent is quadratic in \(n\) while the total number of vectors is less than \(3^n\). For the matching lower bound, any completely zero outgoing row forces a relation, and the independent row-zero events each have probability \(3^{-(n-1)}\). Thus almost every defect comes from a single missing outgoing row, not from a balanced signed cycle.

More generally, for a specified left-kernel subspace \(W\), let \(k\) count the nonzero restricted coordinate forms \(e_i^*|_W\), and group them by projective class with multiplicities \(k_1,\dots,k_j\). For each pair crossing the support the probability of its constraint is \(1/3\); inside the support it is \(1/3\) for proportional forms and \(1/9\) for independent forms. Hence
\[
 \Pr(W\subseteq\ker_{\rm left})
 =3^{-k(n-k)-\sum_a\binom{k_a}{2}-2\sum_{a<b}k_a k_b}.
\]
Ordinary subspace-lattice Möbius inversion \(\mu(0,W)=(-1)^{\dim W}3^{\binom{\dim W}{2}}\) gives an exact finite formula for the full-rank probability if more than the first moment is wanted.
