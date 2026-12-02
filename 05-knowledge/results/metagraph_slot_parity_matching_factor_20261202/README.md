# Parity of class slots, folded lines, and matchings in the tiling metagraph

This is the metagraph defined by nonpath complementation \(\phi\) on Hamiltonian-path tilings, not the [physical single-arc Fourier quotient](../a000568_fourier_metagraph_spectrum_20261202/README.md). The [signed-bundle construction](../metagraph_black_line_bundles_20261201/README.md) keeps every orbit and its sheet information. Here we ask what survives if we intentionally retain only parity, and what that parity predicts about packings of metagraph lines.

## Three parities, three different readings

Write \(\tau\) for axis reflection. It commutes with \(\phi\) and induces converse on classes. For n≥3 the axis has a fixed tile, so \(\tau x=\phi x\) is impossible. Thus a blue tile pair is a two-element orbit with both tiles fixed by \(\tau\), while a black bundle before final endpoint compression is a four-element orbit with two actual black lines.

Each class has an odd number \(K=H/|\mathrm{Aut}|\) of tilings, by the presentation-fibre rule, Rédei parity, and odd order of tournament automorphism groups. In the converse quotient mark a vertex F if it is self-converse and P if it is a pair of distinct converse classes. At F the symmetric tile count \(s\) is odd, because \(\tau\) permutes an odd set by fixed points and transpositions. The remaining entries come in pairs. Count loops twice in every incidence degree. Then the blue and already-folded black degrees are exactly
\[
\begin{array}{c|cc|c}
 &d_{\rm blue}&d_{\rm black}&\text{original tilings represented}\\
 F&s&(K-s)/2&K\\
 P&0&K&2K .
\end{array}
\]
The second row is the easily lost distinction: a merged vertex displaying an **even** tiling total has **odd** black degree. The first row has odd blue degree and unrestricted parity for folded black degree; before folding its black degree is even. For example every connected component of the blue graph contains an even number of F vertices. For a set of P vertices, the parity of black edges crossing its boundary equals its cardinality modulo two, counting all black orbit multiplicities. Neither of these statements identifies Hamiltonian counts with tiling slots when automorphisms are nontrivial.

There is a universal converse to this bookkeeping, in an **abstract** model. Prescribe each class's labelled slots, the involution \(\tau\) on the slots, and a blue/black multigraph with the degrees displayed above and any specified sheet splits on P-to-P bundles. Match the fixed slots by the blue line incidences. Match the two-slot \(\tau\)-orbits by the black line incidences. For each pair of such orbits, choose the parallel or crossed matching to produce the requested sheet sign when both classes are paired. A loop uses two distinct incidence slots. This constructs a fixed-point-free \(\phi\) commuting with \(\tau\) with no edge joining a slot to its own \(\tau\)-mate. So class degrees and sheet data are sufficient for an abstract slot permutation, but not for the actual tournament tilings: actual \(\phi\) has to be bitwise complement in a common path-coordinate system. This is a precise baseline against which to measure constraints beyond parity.

## A parity factorization for line packings

Make three loopless adjacency matrices over \(\mathbb F_2\), retaining odd multiplicities:
* A for **all original** blue and black lines, on unmerged classes;
* B for the blue graph on F vertices;
* D for the **black P–P** graph, on merged P vertices.

In D the two sheet multiplicities are added, or equivalently subtracted, modulo two. Loops are discarded in these matrices because they occupy just one class and are not edges of a vertex-disjoint ordinary matching.

Let \(N=I+\tau\) on the unmerged class vector space in characteristic two. Then \(N^2=0\), and the filtration
\[
 0\subseteq\operatorname{im}N\subseteq\ker N\subseteq W
\]
is A-invariant. Its three successive diagonal operators are D, B, D. Indeed the pair sums span \(\operatorname{im}N\), a mixed F–P incidence cancels on a pair sum, and each P–P bundle acts there by its total. Modulo pair sums the fixed classes remain, and black F–F lines occur in pairs, leaving just B. Finally N identifies \(W/\ker N\) with \(\operatorname{im}N\), transporting the same operator. It follows that
\[
 \det(tI-A)=\det(tI-B)\det(tI-D)^2\quad\text{over }\mathbb F_2.
\]

Equivalently, write \(M_G(z)=\sum_j m_j(G)z^j\) for the parity polynomial of j-edge matchings. Edges are actual undirected line instances, matchings share no vertices, and loops are excluded. If U is the unmerged multigraph, F-blue and P-black are the two subgraphs specified above, then
\[
 M_U(z)=M_{\mathrm{F\text{-}blue}}(z)\,M_{\mathrm{P\text{-}black}}(z^2).
\]
This also has a direct proof: the reflection involution cancels every matching not fixed by it. An F–P orbit would reuse its fixed endpoint if included, and black F–F or within-P loop orbits cannot be included either. What remains is an arbitrary blue matching on fixed classes and an arbitrary black-orbit matching on pair vertices. Each black orbit chosen contributes two original lines. This is a genuine statement about disjoint **metagraph edges**, not vertex-disjoint cycle packs inside a tournament. In particular, the original full perfect-matching count is odd iff both smaller perfect-matching counts are odd. Large even black bundles and mixed edges may exist and affect other observables while disappearing entirely from this test.

## Small sizes and the failure of one parity to determine another

At order five, the twelve original classes give eight F vertices and two P vertices. The parity matching polynomial of the unmerged graph is \(1+z^4\): the blue graph already gives this polynomial and the induced P-black graph gives 1. Thus odd black degrees at the P vertices do not imply the P vertices can be matched to one another. Their incidences to F disappear from this particular parity count.

At order six the two factors are already nontrivial: \(M_{\mathrm{F\text{-}blue}}=1+z^2+z^4+z^6\) and \(M_{\mathrm{P\text{-}black}}=1+z+z^3+z^4+z^5+z^7\). At order seven the direction of the obstruction changes: the P-black adjacency is nonsingular over \(\mathbb F_2\), but the blue fixed-class adjacency is singular.

| Tournament order | Original classes | F | P | Rank of A | Rank of B | Rank of D |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 0 | 2 | 2 | 0 |
| 4 | 4 | 2 | 1 | 2 | 2 | 0 |
| 5 | 12 | 8 | 2 | 8 | 8 | 0 |
| 6 | 56 | 12 | 22 | 48 | 12 | 18 |
| 7 | 456 | 88 | 184 | 448 | 80 | 184 |

The earlier [8+9 construction](../metagraph_catalan_persistent_bundles_20261201/README.md) illustrates the information discarded: the same odd bundle total can encode distinct sheet choices, and a balanced \(m+m\) bundle can disappear modulo two while still supporting actual routes. The factorization is exactly what survives this deliberate compression, not a characterization of the metagraph or of the path spectrum.

Replay: node replay.js constructs class fibres by following actual directed Hamiltonian paths, verifies the incidence identities and the three invariant blocks through order seven, and independently enumerates the parity matching polynomial through order five.
