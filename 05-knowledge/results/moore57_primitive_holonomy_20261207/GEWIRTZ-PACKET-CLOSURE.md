# Gewirtz: closing subgroup packets, counting arbitrary pairs

This continues [the four-group holonomy reduction](README.md) for a hypothetical degree-57 Moore graph. The results in §1 are exact finite obstructions; §§2–3 apply even to sharp sets with no packet structure. Neither shows that the Moore graph does not exist.

## 1. Closing size two

A sharply transitive permutation set \(S\) hits each ordered pair of slots exactly once. If \(S\) is a union of cosets of \(H\), then \(H\) acts freely and \(|H|\mid56\): any nontrivial element of \(H\) fixing a slot would cause a collision inside a packet. The preceding test excluded \(C_7\). We now exclude \(C_2\) in both of the remaining Gewirtz actions, so every nontrivial subgroup is excluded by Cauchy's theorem and refinement to order-2 or order-7 cosets.

In either group all 280 fixed-point-free involutions are conjugate, so choose one \(t\). Left translate \(S\) so it includes the identity packet. Each coset \(g\langle t\rangle\) places marks at the images under \(g\) of the 28 two-element orbits of \(t\), in a \(28\times56\) grid. Within a row its two cells account for both choices of coset element, for either source slot in that orbit. Sharp transitivity is exactly a disjoint union covering the grid. There are 1,512 open cells after the identity packet, and 27 packets to choose.

| PrimGrp case | All packets | Candidates disjoint from the identity packet | Exact cover |
|---|---:|---:|---|
| 56,4 | 20,160 | 5,076 | Impossible |
| 56,5 | 40,320 | 10,152 | Impossible |

The [exact replay](two_packets.py) branches on a cell of minimum remaining candidate count. A branch must pick some packet containing that cell. As a second valid pruning rule, properly coloring the graph of pairwise disjoint packets with fewer than the number of packets still needed rules out the branch: a cover would require a clique of that size. The checker greedily constructs the actual independent color classes; there is no solver timeout or presumed lower bound. Overlap and all coloring decisions use integer bit masks. The binary and ternary linear relaxations of the packet cover both accept the target, so a bare span test does not give this conclusion.

By inversion the same applies to the opposite coset convention. In particular an arbitrary sharp set, if one exists in either Gewirtz action, has trivial stabilizer under left translation and under right translation: a nontrivial stabilizer would partition it into forbidden cosets. Its 56 normalized left translates containing the identity are therefore all distinct. This is not a claim about two-sided stabilizers or arbitrary sharp-set existence.

## 2. Exact difference of coincidence counts

Take an arbitrary sharply transitive set in either action. Of its 56 permutations let \(d\) swap the projective point and line banks, and \(56-d\) preserve them. Write \(X_{pq}\) for the number of preserving maps taking point \(q\) to point \(p\), and \(Z_{\ell q}\) for the number of swapping maps taking point \(q\) to line \(\ell\). Let \(A_{p\ell}\) be the incidence matrix of \(\mathrm{PG}(2,4)\). The mark count from the main note gives
\[
2X=AZ+kJ,\qquad k=(16-d)/3.
\]
Incidence gives \(A^\mathsf{T}A=4I+J\); \(A\) has all margins 5, and \(Z\) has all margins \(d\). Multiply the displayed equation by its transpose on the left. The three correction terms give
\[
X^\mathsf{T}X-Z^\mathsf{T}Z
=\tfrac14(d^2+10kd+21k^2)J
=\frac{16(28-d)}3 J.
\]
Thus after centering, the two image-count matrices have identical Gram matrices. On an individual diagonal, subtract the contributions of identical maps. The difference between the two banks' counts of unordered coinciding pairs of images of a specified point is \(5(28-d)/3\).

For two members in the same bank, the relative map is bank-preserving and fixed-point-free on the 56 slots. The exact projective replay reads off the following possibilities inside the collineation half of the full Gewirtz action (and hence an upper list for the smaller action):

| Relative order | Fixed projective points | Fixed projective lines | Number of permutations in the full action |
|---:|---:|---:|---:|
| 4 | 1 | 1 | 2,520 |
| 7 | 0 | 0 | 5,760 |
| 8 | 1 | 1 | 5,040 |
| 14 | 0 | 0 | 5,760 |

Consequently a pair in the same bank can agree at at most one source point. The 21 diagonal identities sum to an exact difference of \(35(28-d)\) between the numbers of pairs with relative order 4 or 8 in the two banks. The difference in the sizes of the two banks' entire pair sets is \(55(28-d)\). Subtracting gives
\[
\#\{\text{preserving pairs of relative order divisible by }7\}
-\#\{\text{swapping pairs of relative order divisible by }7\}
=20(28-d).
\]
In the \(d=7\) case, this forces 420–441 such pairs among the 1,176 pairs of the 49 preserving transports. For \(d=49\) the opposite bank carries the same constraint. **Work in powers of seven is still forced at the minimum-swap edge, but not by grouping the entire sharp set into seven-element packets.** The relative-pair counts apply at any normalized branch edge in a Gewirtz chart.

## 3. Minimum-swap edge: pinning both ends of every repeated mark

At \(d=7\), each point column of \(AZ\) is odd entrywise. Keep the selected lines with odd multiplicity, with support size \(s\in\{5,7\}\) (four lines cannot cover 21 points; there are only seven occurrences). If \(b,c\) are the numbers of points covered three and five times by this odd support, two counts give \(b+2c=(5s-21)/2\) and \(3b+10c=\binom s2\). For \(s=5\) this forces one point on all five lines, a full pencil, and the two unused occurrences are of a single line. For \(s=7\) it forces seven triple points and no fivefold points; each selected line contains three triple points, and each pair of the seven triple points is on a selected line. This is a Baer Fano subplane. The pencil falls in two types, according as the doubled line belongs to that pencil (one entry of multiplicity 3) or not (one entry of multiplicity 2). The three possible point-column collision counts are therefore 0, 3, 1, respectively.

Apply the same argument to the inverse sharp set in the dual plane. Now it describes the *rows* of \(Z\): a pencil is five collinear points, and a Fano support is a seven-point Baer subplane. Consequently
\[
Z=Z_0+2P,
\]
where \(Z_0\) is binary and \(P\) is a **partial permutation matrix**. Every repeated image is thus marked at both ends: its row and column are both pencil type, and both are inside types or both outside types according as that entry belongs to \(Z_0\). In particular the three pattern counts agree separately for source points and source lines. This matching constraint is stronger than balancing the totals of the two banks.

Write \(n_F,n_{\rm out},n_{\rm in}\) for the three counts at one end. The 7 swapping maps supply just 21 unordered pairs, each able to coincide at at most one point, so
\[
n_{\rm out}+3n_{\rm in}\le21,\qquad n_F\ge 2n_{\rm in},\qquad n_{\rm in}\le7.
\]
Indeed \(n_{\rm out}+3n_{\rm in}\) is exactly the number of swapping pairs of relative order 4 or 8. Its complement gives the sharper preserving seven-order count \(441-n_{\rm out}-3n_{\rm in}\). These are local arrangement constraints at the edges with the fewest swaps; there is not yet a proof that such an edge must occur, or that the edge constraints cannot coexist.
