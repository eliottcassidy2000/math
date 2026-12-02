# Even and odd subgraphs in a degree-57 Moore construction

An **orientation-even graph** is one for which every automorphism reverses an even number of edges in any chosen reference orientation. A graph is orientation-odd if it has a negative automorphism. For instance, a pentagon is odd because a reflection reverses all five cyclically oriented edges. A graph can have odd degree at every vertex and still be orientation-even. Royle, Praeger, Glasby, Freedman and Devillers proved that at a fixed order the number of unlabelled orientation-even graphs equals the number of unlabelled tournaments. The repository's signed Fourier basis explains how to use the equality here. An even graph type supplies one invariant line of tournament functions. For an odd type a negative stabilizer cancels its character when one averages over labels. [Primary theorem](https://doi.org/10.1007/s10801-022-01197-0) · [THM-4721, twisted Burnside and Walsh basis](../../../01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md) · [Graded Fourier theorem](../a000568_fourier_metagraph_spectrum_20261202/README.md)

**CONDITIONAL on existence.** A degree-57 diameter-two Moore graph has 3,250 vertices. Every adjacent pair has no common neighbor and every nonadjacent pair has exactly one. The whole graph would be orientation-even. It would contain the following specific, overlapping induced subgraphs at each pentagon. [Global character proof](LAYERS.md#vertex-rooted-parity-and-the-full-graph) · [Open status and the earlier nonexistence claim](https://arxiv.org/abs/2210.09577)

| Subgraph selected at one pentagon $C$ | Forced conclusion |
|---|---|
| $C$, its 275 outside neighbors, and all their mutual edges | The base and outside layer are individually odd. Their 280-vertex union is even. Choosing any collection of whole outer cycles pairs even and odd assemblies exactly, both as actual vertex subsets and as unlabelled types. [Layer theorem](LAYERS.md) |
| $C$ and a disjoint pentagon $D$ with all edges between them | Exactly $2,316,600+f$ partners give an even union and $55,346,599-f$ give an odd one. The sole parameter $f$ counts the Petersen graphs containing $C$, with $0\le f\le55$ and $f\ne54$. [Ten-vertex classification](TILES.md) · [Local incidence proof](CONTACTS.md) |
| All ten-vertex sets admitting a partition into two pentagons, counted once per set | If $E,O$ are their even and odd counts, then $O-9E=1,002,043,044,802,800$. Each count separately is determined by the total number of induced Petersen graphs. [Multiplicity proof](TILES.md#counting-distinct-induced-ten-vertex-sets) |

![Diagrams of the odd and even ways to attach two pentagons by three edges](three-contacts.png)

The left graph has an automorphism exchanging the two cycles which reverses an odd number of edges. In the right graph the two cyclic attachment patterns differ, so an exchange is impossible; both of its automorphisms have positive character. The left shape must occur exactly 29,700 times per base pentagon. The two ordered versions of the right shape total $29,150+10f$. These numbers depend on retaining the attachment pattern after counting cross edges.

A visible pentagon rotation can also lift to the wrong order. If a construction requires an order-five automorphism rotating its pentagon, every boundary permutation cycle length divisible by five must occur with multiplicity divisible by five. Of the 451,276 abstract cycle types on 55 sheets, 167,185 pass this exact local test. [Rotation-lift proof](LAYERS.md#which-rotations-lift-with-their-original-order)

There is also a compatibility condition across pentagons. Fix one root and mark each of its 89,376 fundamental pentagons if its number of orientation-even partners is odd. On physical leaf edges this word is a binary sum of six-cycles coming from Petersen subgraphs. It obeys 4,731 independent parity checks at leaf vertices and across branch matchings. [Derivation, rank and Petersen failure boundary](ROOT-VOTES.md) · [Concurrent rooted sign and forest gluing theorem](../moore_even_graph_gluing_20261202/README.md)

## What suffices for reconstruction

The local counts above are necessary tests on a candidate. Two separate results give sufficient conditions with all labels still present.

* A **two-graph** is a triple system with an even number of its triples on every four vertices. A degree-57 Moore graph exists **if and only if** there is a two-graph on 3,250 vertices in which every pair belongs to 112 or 3,136 triples. A valid system recovers the whole labelled Moore graph from a single rooted link. Two tournaments supply a symmetric sign matrix via entrywise multiplication of their skew sign matrices, and the triple products give this system. Positivity of three-by-three Gram matrices proves the converse. [Proof and inverse](TWO-GRAPH.md)
* At a proposed edge, the 3,136 residual cells form a $56\times56$ array. Odd direct-plus-two-step route counts on all nonrook pairs, together with $\sum_v d(v)^2\le56^2\,55^2$ in the residual graph, suffice to reconstruct a Moore graph. The binary route code of a valid chart also recovers the two axes. A four-corner switch preserves the entire binary route matrix while increasing 216 exterior degrees, illustrating the need to control multiplicities. [Binary grid proof](BINARY-GRID.md)

A pair of tournaments can retain information about an odd graph type that vanishes for one tournament. For tournament signs $x,y$ on the same pairs, the kernel $\sum_{F\simeq G}\prod_{e\in F}x_e y_e$ survives simultaneous relabelling for **any** simple graph type $G$. Direction changes occur twice. At $x=y$ its value equals the number of labelled copies of $G$ on the chosen vertex set. For the one-observer theory, the sign of a graph automorphism remains and only the even types survive. This explains which change of observable allows the exact two-graph criterion. The target is the relative triple system on common labels. Neither a count of tournament classes nor a choice of one arbitrary tournament identifies the physical matchings. [THM-4722, equivariance obstruction](../../../01-canon/theorems/THM-4722-no-equivariant-bijection-tournaments-even-graphs-for-every-n-sylow-hall-violator.md) · [Prior two-shore and independent row/column marking work](../prime_clocks_plane_tournaments_20261201/README.md#binary-matrices-and-simple-groups)

## Reproducibility and remaining question

Run these from this directory with Python 3. The six mathematical checks use the standard library.

```sh
python3 -B tile_check.py
python3 -B contacts_check.py
python3 -B two_graph_check.py
python3 -B grid_check.py
python3 -B layer_check.py
python3 -B votes_check.py
```

The first script enumerates all admissible ten-vertex matchings and all unmarked graph automorphisms, and combines their signs with the contact counts. The second tests every labelled contact pattern at all 12 Petersen pentagons and all 1,260 Hoffman–Singleton pentagons. The resulting even/odd disjoint-partner counts per base are respectively $1/0$ and $605/204$. The third tests every rooted link in Hoffman–Singleton and the fourth tests every rooted edge of both graphs. The fifth checks the layer reflection signs and the order-five lift criterion. The sixth independently row-reduces the leaf and interface checks at every root of both known graphs. The [diagram source](draw_tiles.py) uses Pillow. The remaining degree-57 task is to produce compatible labelled incidences for every base or prove that no such system exists. The local parameter $f$ may vary with the base.
