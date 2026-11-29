# Which tournaments and arc reversals do the matching signs identify?

**PROVED.** Let \(n=2m\ge4\). Fix the order of the vertex labels and retain the signed terms indexed by all perfect matchings, before summing the Pfaffian. There are precisely \(2^{\binom{n-1}{2}}\) attainable lists, each arising from \(2^{n-1}\) tournaments. At six vertices, five *fixed* arc directions are both necessary and sufficient for universal recovery of the ordinary Hamiltonian-path count \(H\) from this list. The five successive arcs of **any pentagon** suffice. With adaptive queries, exactly **four** arc directions suffice at every six-site fiber. A prescribed one-arc change in \(H\) can require five even adaptively.

## The kernel in every even order

Use bits for differences between two labeled tournaments. A changed edge \(ij\) has bit \(x_{ij}\). The change in the term of a perfect matching is its sum of bits mod two; the permutation sign cancels. If all sums vanish, switching between two pairings on any four sites and completing identically elsewhere shows that every four-cycle sum vanishes. Consequently
\[
                  x_{ij}=s_i+s_j+c .
\]
Indeed the sums on triangles through a fixed root are all equal: two sharing another vertex differ by a four-cycle, and the other pairs of triangles are linked by these comparisons. Take this common sum for \(c\), and recover the remaining spins from the root edges. Conversely on every perfect matching this prescription has sum \(\sum_i s_i+mc\). The exact kernel \(K\) has this one parity constraint, with simultaneous complementation of all \(s_i\) identified. Its dimension is \(n-1\). This proves the list-size and fiber-size assertions. In particular the earlier 11 even-cut invariants at order six determine the 10-bit signed-term list, while the list itself retains one fewer bit. Its *abstract* two-sheet graph forgets even that list. [Six-site Pfaffian cover](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md)

## Why recovering a scalar count still needs these directions

As a function on the independent signs of all edges, \(H\) has a nonzero Walsh coefficient at every two-edge path, and at every four-edge path when present. These are special cases of the even-linear-forest formula: in the expansion of the indicator of an ordered path, either direction on a prescribed contiguous even-length block gives the same monomial sign, and the block arrangements add with that sign. [THM-4761, forest identity and Walsh decomposition](../../../01-canon/theorems/THM-4761-random-tournaments-the-forest-identity-is-the-walsh-chaos-decomposition-of-kappa.md)

If changing a fixed set of edges preserves \(H\) for **every** input tournament, the multiplier of every such character must be positive. Adjacent edges therefore have equal change bits. The line graph is connected, so the only global translations preserving \(H\) are the identity and total reversal. Both do preserve it. For \(n\ge5\) the same holds even for the signed gain \(\Delta_e H(T)=H(T^e)-H(T)\) at a *single specified* edge. Its Fourier support retains exactly the terms containing \(e\). Wedges first force agreement of all edges incident to \(e\). For a disjoint edge \(zw\), write \(e=xy\) and choose a fifth site \(a\). The path \(a,x,y,z,w\) has nonzero coefficient; its other three bits already agree. Hence the bit at \(zw\) agrees too. At four sites an opposite disjoint edge need not affect the gain.

Thus a *fixed binary-linear* summary of universal \(H\) needs at least \(\binom n2-1\) bits, attainable by specifying orientation up to converse. If all matching terms are given in advance, the minimum additional fixed linear bits is \(n-2\) when \(4\mid n\) and \(n-1\) when \(n\equiv2\bmod4\). Indeed total reversal belongs to \(K\) exactly when \(m\) is even, and any allowable remaining kernel must be contained in that reversal line. Independent linear functionals on \(K\) give achievability. The fixed raw-arc problem needs \(n-1\) in **both** cases: reading even one arc rules out total reversal from the remaining kernel. These are statements about universal fixed measurements, not the information needed after recognizing an individual tournament.

For a set \(S\) of measured arcs, regard their unordered pairs as a graph on all \(n\) sites. The following classification says exactly when the term list and these readings suffice.

| Components of \(S\) | Necessary and sufficient condition |
|---|---|
| Connected | It is nonbipartite, or it is bipartite and the size of one color class has parity different from \(m\). |
| Two components | Both have odd order and at least one is nonbipartite. |
| Three or more | Recovery fails. |

For \(c=0\) the spins are constant on the components, subject to \(\sum s_i=0\). Only a connected graph, or two odd components, eliminates nontrivial cuts. For \(c=1\) each component would need a two-coloring, and the total number of ones would have parity \(m\). A connected bipartite graph has one fixed color-size parity because \(n\) is even. On two odd components either global parity is attainable. This proves the table. For sharpness at \(n-1\), choose a spanning tree whose two color classes have sizes \(1,n-1\) for even \(m\), or \(2,n-2\) for odd \(m\).

## Reading a pentagon

At six sites, keep the root unmeasured and read a five-cycle on the remaining labels. The two components have odd orders \(1,5\), and the second is nonbipartite. The test recovers **every arc**, including all five root arcs. Deleting any one of the five readings leaves a path and a singleton. Its residual ambiguity reverses exactly the two triangles on the opposite color triples, with the root assigned to the smaller color class of the five-site path (so both triples have size three). This can change \(H\). For the Monster clock one may name the root 11 and the leaves \(13,2,5,3,7\), reading directions around that pentagon. The cycles here specify *what to measure* in a given tournament. They do not supply tournament directions for the primes. [How the arithmetic identifies 4 and \(13^2\) on the order-11 clock](MONSTER.md)

The five measured leaf pairs form a pentagon in \(KG(5,2)\) under disjointness, as do the five unmeasured leaf pairs. Their five intervening matching edges constitute a Petersen perfect matching. One of the pentagons lifts to two pentagonal faces and the other to one decagon: in the explicit \(G(10,2)\) lift the two return signs are opposite. The label permutation group is transitive on the decompositions, vertex gauges preserve both signs, and negating all voltages exchanges the signs. Thus either projected pentagon is an optimal fixed set of readings. For example, with binary convention \(i\to j=1\) for \(i<j\), the [replay](matching_decoder.py) counts 72 pentagon choices when the isolated root is allowed to vary.

## The adaptive four-question result

**FINITE-EXACT.** On a known labeled fiber \(U\), terminate at any subset on which \(H\) is constant. Otherwise choose a raw arc whose bit splits it into nonempty parts. Its optimal worst-case remaining depth is one plus the minimum over legal queries of the larger depth of the two parts. The same recurrence using all linear sign questions permits a comparison with unrestricted parity queries. Affine offsets only exchange the two parts.

The previous six representatives cover all six-site tournaments up to cuts, relabeling, and converse. These maps transport query columns; cuts also translate the stored signed-term fiber. To use that orbit reduction for the *function* being queried, an even cut leaves a six-site fiber unchanged, and an odd cut takes it to precisely the opposite fiber, also its image under total reversal. Total reversal preserves \(H\) and the signed gain at any identified edge. Thus no assumption that arbitrary switching preserves \(H\) is needed. [Representatives and certificates](../tournament_11_plus_4_petersen_pfaffian_20261129/replay.py)

On each of the six fibers the minimax depth for \(H\) is four with raw queries, and remains four when all parity questions are allowed. For the signed gain at one specified edge, the following counts concern the fifteen choices of that edge on each representative.

| Mask | Raw/parity depths 4/4 | 5/4 | 5/5 |
|---:|---:|---:|---:|
| 0 | 9 | 0 | 6 |
| 64 | 4 | 3 | 8 |
| 128 | 3 | 2 | 10 |
| 320 | 0 | 15 | 0 |
| 1280 | 15 | 0 | 0 |
| 1312 | 9 | 6 | 0 |

When the known fiber may determine the fixed questions, the six representatives in table order admit respectively \(0,0,0,5,81,81\) four-arc sets that recover \(H\) nonadaptively. To count them, let \(J\) consist of kernel translations preserving \(H\) on this individual fiber. A set of queries works exactly when every kernel element vanishing on it belongs to \(J\). Thus the ability to choose later questions after earlier answers is essential on the first three fibers.

The four independent switches in the earlier 11+4 description and the four adaptive queries here solve different information problems. The latter recover only the scalar \(H\) from the smaller ten-bit term list. Run the [decision and distance replay](matching_decoder.py) with `python3 -B matching_decoder.py`.
