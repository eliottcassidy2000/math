# Tournament multiplication from 5 to 10 to 50 Moore addresses

Built explicit five- and ten-vertex tournament decoders for Petersen and Hoffman–Singleton and a strong fifty-vertex product host for the earlier exact degree-57 quotient. The small decoders recover the **actual known graphs**. The 50-vertex construction recovers an **integer quotient candidate only**; it is not a degree-57 Moore graph.

## 1. Five tournament vertices determine ten Petersen sites

Let S be the cyclic tournament on Z/5, with i→j when j−i is 1 or 2. Its cyclic successor is not a separate mark: among the two outneighbors, it is the one beating the other. This yields a pentagon as the undirected successor graph, and its complement is the pentagram. Put two sites above each tournament vertex: one forms the pentagon on the five labels, one the pentagram. Connect equal labels by spokes. This is the Petersen graph. The decoder commutes with relabeling; it needs neither an externally marked cyclic order nor a chosen origin.

## 2. Ten addresses from an actual product, and a one-arrow synchronizer

The lexicographic tournament product T[U] has ordered-pair vertices: the first differing coordinate decides the arrow, using its own factor tournament. Let L be the two-vertex tournament. The pure product U=L[S] has shores P,Q of five vertices, distinguished by outdegrees 7 and 2. Each shore supplies a cyclic order. Pick an origin on each, index the addresses by i,j in F5, and decode five sites per address. Put internal cycle steps ±1 on P_i, ±2 on Q_j, and a matching between every opposite pair of addresses via y=x+ij. This is [Hafner's affine form of Robertson's construction](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77). The full label-level Moore identity is checked, with no use of isomorphism lookup. Replacing the origins by i'=i+a,j'=j+b can be absorbed by x'=x−bi,y'=y+aj+ab, so even the plain product determines the graph up to isomorphism. This complements the repo's [older ten-vertex Paley decoder](../collatz48_ogg_carries_hoffs_ten_20261130/README.md), by using literal tournament multiplication.

There is a distinction between this graph-on-sites decoder and reading **a Petersen graph directly on the ten named addresses** for reuse inside a larger product. The plain U has two independent shore rotations: their action is transitive on the 25 cross pairs. An equivariant connected cubic graph on those same ten addresses cannot have all or none of its cross pairs. So the two phases cannot be synchronized by plain U alone.

One arrow is sufficient, and minimal for this purpose. Reverse P_0→Q_0 in U to get W. The two exceptional outdegrees 6 and 3 recover the origins; the other four vertices in each shore have outdegrees 7 and 2. Successor then recovers every label. Now the Petersen decoder on its ten addresses pairs equal indices as spokes, and W also canonically supplies the ten addresses for Hoffman–Singleton. The Petersen *inside* the latter is a different level: every choice of two opposite cells of five sites induces a Petersen, and pairing equal indices partitions the fifty sites into five such graphs.

### The two address rotations have noncommuting lifts

On the Hoffman–Singleton graph let A advance i by one, sending x to itself on P and y to y+j on Q. Let B advance j by one, sending x to x−i on P and y to itself on Q. Both preserve the contact equation. Let Z₀ add one to every site slot without changing its address. Then A⁵=B⁵=Z₀⁵=1 and
$$
AB=Z_0BA
$$
when maps act rightmost first. This is the order-125 Heisenberg group over F5, mapping onto the two commuting address rotations. This gives concrete transport information not stored by the tournament product itself.

In fact this extension of the address rotations does not split. An address-fixing graph automorphism acts dihedrally on each pentagon, as x↦ε_i x+a_i and y↦ε'_j y+b_j. The cross matching forces equal signs everywhere and b_j−a_i=(1−ε)ij. For ε=−1 the mixed difference on a unit rectangle is 2, contradicting separation into row and column terms. For ε=1 all translations are equal. Thus the kernel is exactly the central slot translations, and multiplying A or B by a kernel element cannot change their nontrivial commutator. The decoder up to isomorphism can tolerate arbitrary origins, but it cannot choose graph actions that make both origin shifts commute. The replay verifies the three permutations and the commutator on all fifty actual graph sites.

## 3. What this multiplication can and cannot do at 50

Take the strong product Z=S[W], a 50-vertex tournament. This is not the [previous transitive five-packet host](../moore57_petersen_packet_tournament50_20261130/README.md), even though it decodes the same numerical quotient. There is no need to paint the five packets in advance. In Z, two vertices belong to the same packet exactly when their outneighbor sets differ in at most ten positions. In a packet all disagreement is internal. Across packets there is a third outer vertex on which the two outer neighborhoods disagree, exposing all ten sites of its packet, as well as the disagreement on one of the two endpoints. Within each recovered packet the one-arrow synchronizer recovers the ten labels.

Decode a symmetric quotient B:
* diagonal 2;
* within a ten-packet, 5 on its decoded Petersen edges and 0 on nonedges;
* between packets, 1.

If P is Petersen adjacency, the packet matrix is 2I+5P. Since P²+P=2I+J, the diagonal blocks of B²+B are 56I+65J and the off-packet blocks are 65J (row sum of each packet block is 17). This gives exactly B1=57·1 and B²+B=56I+65J on the 50 recovered addresses. Every fibre has 65 sites in a candidate lift. The product's arrows address the data; a completed site graph would require five nonaffine 650-site packets and jointly compatible site matchings. See the previous packet proof for the girth-five partial lift and obstructions to completing it by its three missing interfaces alone.

### Why the small success does not repeat verbatim

Consider a diameter-two Moore graph decoded from a complete bipartite network of address fibres, with one perfect matching per cross pair and no inter-fibre edges within a shore. This is the common Petersen and Hoffman–Singleton grammar. Allow arbitrary and potentially unequal shore sizes, arbitrary internal graphs, and arbitrary matchings. Assume each shore is nonempty.

The matchings make all fibres the same size s. Every fibre is internally regular (subtract the number of opposite addresses from the fixed full degree). For two sites in one fibre a two-step path cannot leave and return via a matching unless it returns to the same site. Thus the fibre itself must meet the radius-two Moore equality s=1+r², where r is its internal degree. This forces the same r in both shores, hence equal shore sizes m. Between opposite fibres each first site reaches one directly and r via an internal edge on either end. There can be no other routes, and no duplicates, so s=1+2r. Thus r=0 or 2. The nontrivial case is r=2 and s=5; the full degree is m+2. If m>1, between two different same-shore addresses the m opposite addresses must supply exactly the five distinct two-step routes per input, so m=5. If m=1, the graph has degree 3. **This grammar yields only Petersen (m=1) or Hoffman–Singleton (m=5), plus the trivial edge when r=0.** No extension to degree 57 can be obtained merely by enlarging the two shores or the fibre size in this same matching grammar. This is not a no-go theorem for other quotients, including the weighted Petersen-packet quotient above.

## 4. Product path counts: the extra histories

The [March product experiments](../lex_product_H.out) tested H(T[U])=H(T)H(U)^{|T|}; their directed three-cycle counterexample occurs because a path can leave a fibre and later return. The correct decomposition is by maximal consecutive fibre runs, as in the repo's [linear-forest expansion](../../../01-canon/theorems/THM-4757-linear-forest-loop-expansion-of-hamiltonian-paths.md).

More explicitly, let p_k(U) count ordered lists of k nonempty directed paths partitioning U. A permutation with b backward consecutive pairs contributes binom(n−1−b,k−1−b): the b backwards pairs all have to be cut. For a word of runs with r_i occurrences of outer label i, valid when consecutive labels follow an outer arrow, the path count contribution is the product of p_{r_i}. Sum over all full-support run words, counting the words by multidegree and last letter. Each real path has exactly one run decomposition, so this is an exact counting rule and does not enumerate 50! orders.

The replay gives H(S)=15, H(U)=225, H(W)=657, and
$$
H(S[W])=97975603102362163946379924016192022296687096720305.
$$
With a transitive five-vertex outer factor and the same W, the count is only 657⁵=122412804495057. Both decode the same Moore quotient once their five ten-packets are identified (in the transitive product the packets are the strong components). Thus the outer orientation can change ordinary Hamiltonian-path counts enormously, while leaving the disclosed Moore contact counts unchanged. The scalar H does not recover missing site matchings.

Run `python3 verify.py` for the two small graph checks, the 50-address decoder including a relabeling test, and the exact path counts. The concrete tournament adjacency arrays are in `hosts.json`.
