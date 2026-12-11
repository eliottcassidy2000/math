# Integral co-attendance of the 220 Golay repair partitions

December 11, 2026. Start from [the 220 projective hard syndromes](https://app.slack.com/archives/C0CR5PHT4LR/p1796948376537519) of the extended ternary Golay code. Each has four signed repairs of weight three with disjoint supports, giving an unsigned partition \(P\) of the twelve marks into four triples. Record only the 66 pair answers, i.e. let \(m_P\) indicate the twelve edges of the four disjoint triangles. This is a different observer from the signed syndrome or the 15-by-15 duad–matching chart.

**Theorem.** Let \(M\) have these 220 columns, and let \(L\) be the lattice of integer weights on the edges of \(K_{12}\) for which all twelve vertex sums agree. The column lattice has full rank 55 in \(L\), with quotient
\[
        L/\langle m_P\rangle \simeq C_2\oplus C_5^{16}.
\]
Its Smith entries in the edge lattice are \(1^{39},5^{15},10\) (and eleven zero rows). The two-part filtration by whether the two designated ports are in the same triple gives:
\[
\begin{array}{c|r|r|l}
\text{ports}&\#P&\text{rank}&\text{nonzero Smith entries}\\\hline
\text{together}&40&29&1^{28},3\\
\text{apart}&180&54&1^{38},5^{15},10\\
\text{all}&220&55&1^{39},5^{15},10 .
\end{array}
\]
In particular, **any single together partition**, added to the 180 apart partitions, restores the full integral lattice, not just its rational span.

## The exact Gram law

For a fixed duad, ten triples contain that duad, and each triple belongs to four hard repair partitions; the diagonal is 40. Two overlapping duads are both present exactly when their union is the same triple, and thus have entry 4. For two disjoint duads, a partition containing both assigns an additional mark to each. Their resulting two triples have union a hexad, and conversely two disjoint triples with a hexad union determine a unique repair partition. There are four hexads containing the specified four marks, by \(S(5,6,12)\). Each permits two assignments of its two other marks to the duads, giving 8.

Write \(A\) for the triangular graph adjacency (duads adjacent when they overlap), and \(J\) for the all-ones matrix. The row Gram is
\[
            MM^\top=8J+32I-4A.
\]
The triangular graph has eigenvalues \(20,8,-2\), on the constants, the eleven independent vertex differences, and their 54-dimensional complement. This also follows from \(A=B^\top B-2I\) for ordinary vertex-edge incidence, since \(BB^\top=10I+J\) on the vertex space. The Gram eigenvalues are therefore \(480^1,40^{54},0^{11}\). This proves the rank and identifies the saturated lattice as \(L\), whose eleven rational equations are exactly equality of vertex sums. The lone 2-torsion has a direct interpretation: every generating column has common degree 2, while \(L\) contains degree-one perfect matchings.

## Exact integral certificate and the missing port edge

The [standalone replay](hadamard_golay_repair_coattendance_smith_20261211.js) uses the six displayed Golay checks, buckets the normalized signed triples by projective syndrome, and checks the Gram entries above. It computes the three Smith lists with exact integer Euclidean row and column operations: once the current row and column clear, a trailing entry not divisible by the pivot is added into its row to restart reduction; otherwise the pivot divides the whole remaining block. All operations are unimodular, so the product of the nonzero entries is precisely the index in the rational saturation.

Let \(\ell:L\to\mathbb Z\) read the edge joining the two marked ports. It is onto, since any together column has value one. The apart lattice has rank 54 and saturation \(\ker\ell\). For a together column \(v\), the index of \(\langle\text{apart columns},v\rangle\) in \(L\) equals the index of the apart lattice in \(\ker\ell\). The Smith lists show that this index is \(2\cdot 5^{16}\), exactly the index of the full column lattice. Containment and equality of indices give equality of lattices. This separates one ordinary missing edge direction from the 16 modular directions which are still missing even with every repair partition present.

The prime \(5\) here is not the 3-adic defect of the original eleven-mark intertwiner, nor the prime 2 from the hexad cross-product chart. The change is caused by choosing a new observer: pair co-attendance of the four candidate repairs.
