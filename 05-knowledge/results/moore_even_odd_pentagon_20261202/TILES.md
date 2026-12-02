# The parity census of two disjoint pentagons

**CONDITIONAL on a degree-57 Moore graph.** For each pentagon $C$, exactly $2,316,600+f$ disjoint pentagons $D$ have an orientation-even induced union with $C$. The remaining $55,346,599-f$ have an orientation-odd union. Here $f$ counts the induced Petersen graphs containing $C$. In particular, knowing the even count recovers the number of Petersen completions of this particular pentagon. These are rooted counts of partners; a second calculation below counts actual ten-vertex subsets globally.

## The ten-vertex test

The edges between $C$ and $D$ form a matching. Two matched pairs cannot be consecutive on both cycles, since that makes a quadrangle. Conversely that restriction suffices for the ten-site graph to have girth five, since any cycle crossing the matching at least four times has length at least eight. The [contact calculation](CONTACTS.md) gives the multiplicity of each shape per $C$. For two or three contacts, $(s,t)$ counts edges induced by the matched sites on $C,D$ respectively.

| Contacts | $(s,t)$ | Partners per $C$ | Full automorphism group order | Negative automorphisms |
|---:|---|---:|---:|---:|
| 0 | $(0,0)$ | $36,383,149-f$ | 200 | 100 |
| 1 | $(0,0)$ | $18,933,475+5f$ | 8 | 4 |
| 2 | $(0,0)$ | $772,200$ | 4 | 0 |
| 2 | $(1,0)$ or $(0,1)$ | $757,625-5f$ each | 2 | 0 |
| 3 | $(1,1)$ | $29,700$ | 2 | 1 |
| 3 | $(2,1)$ or $(1,2)$ | $14,575+5f$ each | 2 | 0 |
| 4 | $(3,3)$ | $275-5f$ | 8 | 4 |
| 5 | $(5,5)$ | $f$ | 120 | 0 |

**FINITE-EXACT classification, independent of the unknown host.** The following finite proof retains automorphisms that exchange or change the designated pentagons. Select the first set of $j$ matched positions in increasing order. Select an ordered $j$-tuple of distinct positions on the second pentagon. Discard simultaneous adjacency. At $j=0,1,2,3,4,5$ this leaves $1,25,150,200,50,10$ matchings, respectively. Take the orbits under independent dihedral relabelings of the two pentagons. There are ten ordered shapes, exactly the rows of the table when reciprocal shapes are separated. For each representative, enumerate all partitions of its vertices into two pentagons. Order each cycle in every possible cyclic order and try the two assignments to the original pentagons. Keep the maps preserving all matching edges. Each surviving permutation is an automorphism, since it maps the finite edge set into itself bijectively, and every automorphism occurs exactly once. In a reference increasing orientation count the edges $uv$, $u<v$, for which the permutation sends $u$ above $v$. The last column counts permutations for which this number is odd. [Executable proof](tile_check.py)

Two mechanisms explain the change of parity. One contact allows an independent reflection of the first pentagon fixing the attachment and reversing five edges. At three contacts of type $(1,1)$ a shore-exchanging involution interchanges the cycles and reverses the three spokes when they are all oriented from the first cycle to the second. Orient one cycle and transport this orientation to the other by that involution. All ten cycle directions are then preserved. The three-contact types with two adjacent pairs on one shore admit no shore exchange. At four contacts the graph is Petersen with one edge deleted. Its two degree-two vertices identify the missing edge. An automorphism interchanging those endpoints has opposite character before and after deletion. The complete Petersen graph is even, and its edge stabilizer contains such an interchange.

Thus 29,700 odd three-contact partners occur at **every** central pentagon, alongside at least 29,150 even three-contact partners. Both ten-vertex types have thirteen edges. Each even type contributes a nonzero one-tournament invariant Fourier line, and the orbit sum for each odd type is zero. Averaging away the negative stabilizer is precisely the mechanism in the equinumerosity theorem. This statement concerns graph types indexing lines; partner counts measure their occurrences in one putative graph. [Signed Fourier basis](../a000568_fourier_metagraph_spectrum_20261202/README.md)

## Counting distinct induced ten-vertex sets

Let $P$ be the total number of induced Petersen vertex sets in the hypothetical graph. Let $E,O$ count, by orientation parity, all ten-vertex sets admitting a partition into two pentagons. There are $c=58,094,400$ choices for the base pentagon, and $\sum_C f=12P$. Up to three contacts, a set has one unordered decomposition. Four contacts yield two decompositions and five contacts yield six. The enumeration above checks all three factors. Consequently
$$
 E=67,290,743,520,000+P,\qquad
 O=1,607,659,736,482,800+9P.
$$
Indeed, among the shapes with at most three contacts, the even rows total $2,316,600$ per $C$, and the odd rows total $55,346,324+4f$. Divide these ordered counts by two. Add $P$ even Petersen sets, and add $\sum_C(275-5f)/4$ odd four-contact sets. This gives a construction test which eliminates even the unknown Petersen census: $O-9E=1,002,043,044,802,800$. All these sets overlap in the host. Existence requires their labelled incidences to fit the same Moore equations.

Run from this directory with `python3 -B tile_check.py`. The [contact replay](contacts_check.py) separately tests every base pentagon in Petersen and Hoffman–Singleton. Neither replay constructs a degree-57 candidate.
