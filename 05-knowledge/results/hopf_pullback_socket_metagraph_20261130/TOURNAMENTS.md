# Which two-color socket matching is the tournament metagraph?

**PROVED.** Endpoint restriction and a binary closing-edge test uniquely determine the actual partners of tournament presentations at every order. Retaining the tournament fibers, reflection, all colored degrees, endpoint restriction and even the entire colored multigraph can still leave exponentially many other partner rules. **FINITE-EXACT.** At five sites, 1,024 rules extend the genuine preceding orders. They give 256 colored multigraphs. Four rules produce the genuine multigraph, with the tournament at every node still named.

## The data one can test

Start with an ordered path on vertices 0 through n−1, with each consecutive arc forward. For every chord (i,j), j≥i+2, record 1 for a backward arrow and 0 otherwise. All m=binom(n−1,2) choices are independent. Each word is a socket. Two sockets belong to the same ordinary node exactly when their resulting tournaments are isomorphic. Equivalently, relabel the vertices along a directed Hamilton path. Legal relocations of one vertex at a time already connect all views of a fixed tournament. Its degree is H(T)/|Aut(T)|, since the automorphisms act freely on the ordered paths. This is odd by Rédei's theorem. The axis reflection R takes (i,j) to (n−1−j,n−1−i). A socket is blue if R fixes it, and black otherwise. When the partner commutes with R, both ends of a line have the same color. Folding the nodes by converse is a further operation. [Tournament viewpoint equivalence](../chanpak_tiling_viewpoint_20261123/VIEWPOINTS.md) · [Single-site relocation theorem](../hamilton_path_relocation_connectivity_20261020/THEOREM.txt) · [Grinberg and Stanley on path parity](https://arxiv.org/abs/2307.05569)

The [previous socket construction](../compatible_elliptic_copies_odd_socket_20261130/README.md) characterized arbitrary pairings on named sockets with an axis. We now retain the two endpoint deletions at every size. Each forgets the initial or final vertex of the ordered path and restricts the chord word to the remaining interval. A family of partner maps is **compatible with restriction** if applying a map and then deleting either endpoint gives the same word as deleting it first and applying the smaller map. Every candidate here is an involution on words, commutes with R, has no fixed word and never pairs a word with its reflection. These requirements apply for n≥3. We keep the actual tournament class partition throughout.

**Closure characterization.** The genuine partner flips every chord. Among all systems compatible with endpoint deletion, it is the unique one which changes the closing status of every path at every size: an open path becomes closed by a last-to-first arrow and conversely. Indeed, the free arrow (i,j) is precisely the closing comparison for the interval from i to j. Repeated endpoint restriction applies the test to that interval and forces the bit to change. Every bit is forced this way. Conversely the complement has all the required properties. This extends the [closure interpretation of the longest chord](../metagraph_directed_triads_20261129/README.md).

There is a quantitative form. Let δ_k be the probability that the closing bit fails to change for a uniform k-site word under any given restriction-compatible family. At size n the expected Hamming distance of its partner from the genuine partner is
~~~
Σ_{k=3}^n (n-k+1) δ_k.
~~~
Every interval of k sites restricts to a uniform smaller word. Sum its indicator of failure over the free chords. Thus one can test precisely which lengths account for a discrepancy.

## Exactly how many alternatives survive restriction and reflection?

At n=3 the unique free bit must be flipped. At n=4 the two shorter chord bits (a,b) must both flip and reflection exchanges them. The longest bit flips by a function constant on (00,11) and on (01,10). On the second orbit a flip is compulsory to avoid pairing a word with its reflection. The first orbit gives one free choice. Thus there are two systems through size four.

**Extension theorem.** Given any admissible system through n−1, n≥5, put
~~~
m=binom(n−1,2),    f=floor((n−1)/2),    N=2^(m−1),    F=2^((m+f−2)/2).
~~~
Exactly 2^((N+F)/4) admissible matching extensions exist at n. Consequently the number of entire systems through size h≥4 is 2 to the power of 1 plus the sum of these extension exponents over 5≤n≤h.

Proof. Write a word as (y,b), where b is the longest chord and y comprises every other chord. The two endpoint restrictions determine an involution G of all the y's. Their prescriptions agree on their overlap by restriction at smaller sizes. Every bijective extension necessarily has the form
~~~
(y,b) ↦ (Gy, b ⊕ e(y)).
~~~
The two-point fiber has only the identity and swap permutations. Involution and reflection require precisely e(y)=e(Gy)=e(Ry). Here R on the shorter coordinates commutes with G. There are no fixed points of G, as seen on any three consecutive sites. There are no fixed points of RG either: restrict to the central three sites for odd n, or the central four for even n. There the earlier partner is required to avoid pairing a word with its reflection. These central subintervals are proper. Both noncollision requirements at size n therefore hold for every choice of e.

Of the m chord positions, f lie on the reflection axis, including the longest one. R on y thus fixes F words. Burnside's lemma gives (N+F)/4 orbits under R and G, proving the claim. More precisely there are F/2 orbits of size two, consisting of reflection-fixed y's, and (N−F)/4 of size four. Setting e=0 on any such orbit pairs equal closing statuses. For integers a,b in the binomial ranges, the number of extensions with exactly 2a blue and 4b black same-status lines is
~~~
binom(F/2,a) binom((N−F)/4,b).
~~~
Each modified orbit contributes equally many open-to-open and closed-to-closed lines. The numbers of extension bits at n=5,6,7 are 10,136,4160, respectively. Only one extension always flips the new closing comparison. The theorem concerns labeled presentations, not the number of unlabelled graph isomorphism types.

## A circle of residue classes gives other systems at chosen sizes

One can impose preservation of Hamming distance, meaning that changing one input chord changes exactly one output chord. Every cube isometry is a coordinate permutation followed by translation. To see this, translate its value at zero to zero, inspect the images of the unit vectors, and recover each remaining word from its distances to zero and the units. Endpoint compatibility forces the coordinate permutations to be the identity. Induct on n: both proper endpoint intervals inherit the identity permutation, covering all positions except the unique longest position. The translation on (i,j) must by interval restriction depend only on the span d=j−i. Hence the systems are exactly
~~~
x_ij ↦ x_ij ⊕ c_(j−i).
~~~
The three- and four-site noncollision conditions force c₂=c₃=1. Conversely those two bits ensure noncollision at every size by examining the central subpath, just as above. Thus there are 2^(h−4) systems of cubical isometries through size h≥4, with identical ordinary nodes, odd degrees, blue degrees and black degrees.

**A second characterization.** Within these systems the genuine one is uniquely determined by requiring the transitive node's partner to have n−2 directed triangles at each size. On the genuine partner only consecutive triples are cyclic. At the first differing order n≥5, all proper spans still match the genuine partner. Keeping the outer arrow forward creates exactly the triangles (0,i,n−1) with 2≤i≤n−3, and destroys none. Thus the alternative partner has n−2+(n−4) triangles. The first divergent size is detectable on its tournament isomorphism class. The hypothesis of metric preservation matters here.

For an explicit alternative object, color the positions periodically by residues modulo q≥4. Flip exactly the free chords joining different residues. This system agrees with the genuine one through size q, then first diverges at q+1. As n increases, its transitive partner has
~~~
((q−1)/q²) binom(n,3) + O_q(n²)
~~~
directed triangles. In a sorted triple with successive gaps a,b, the cyclic condition is c_a=c_b different from c_(a+b); path edges have c₁=0. Apart from triples containing consecutive sites, which number O(n²), the condition holds precisely for nonzero gap residues with a+b=0 modulo q. Of the q² possible residue pairs for the gaps, q−1 qualify. Sorted triples with any fixed residue pattern have equal leading count, as follows by partitioning the positions into consecutive blocks of q; triples with repeated blocks contribute O_q(n²). The resulting infinitely many triangle densities are pairwise distinct. Each comparison uses the same class labels and the same reflection semantics. It changes which line ends meet.

## Different socket matchings giving the same complete metagraph

Fix the genuine partner at every smaller size, so G complements all shorter bits. At any n≥5 call y a twin configuration if sites 0 and n−1 compare identically to each interior site. For a twin configuration, its two longest-bit completions yield isomorphic tournaments, by transposing the two endpoints. The status of being a twin configuration is preserved by R. Complementing all shorter chords destroys it: 0 must beat 1 in both pictures, while the other endpoint's comparison to 1 is flipped. On the orbit of a twin configuration under R and G, changing e only exchanges attachments with identical endpoint classes on one side of each exchange. It also preserves color. Each such change is invisible even in the entire colored multigraph with named ordinary vertices, loop counts and parallel multiplicities. Distinct orbits give independent switches.

There are M=2^(m−n+1) twin configurations. The interior path chart supplies m'=binom(n−3,2) choices of bits and n−4 further bits select the comparison of the common endpoint type to the interior positions other than the two forced boundary comparisons. Reflection reverses and complements that list. The count F_t of fixed twin configurations is zero for odd n, since its middle bit would equal its own complement. For even n it is
~~~
F_t = 2^((n−4)/2 + (m'+floor((n−3)/2))/2).
~~~
The G translate of the twin set is disjoint from it. Each relevant orbit therefore meets the twin set in exactly one reflection orbit, giving L=(M+F_t)/2 independent invisible switches. At sizes 5,6,7 one obtains L=2,20,256. In particular at least 2^256 distinct matchings at seven sites share the complete actual colored graph and every preceding genuine matching. Endpoint coherence presents no obstacle to continuing any such choice to higher sizes by the extension theorem. This preserves the actual graph at the stated size; future graphs can differ.

**FINITE-EXACT, complete five-site universe.** All 1,024 extensions of the genuine four-site board give 256 distinct colored multigraphs on named tournament classes; all 256 remain distinct after forgetting vertex names. This holds both for the twelve ordinary classes and for the ten nodes obtained by merging converse pairs. Every graph occurs four times, so the two twin bits account for the full ambiguity at five sites. Fixing the *exact partner word* of the transitive node leaves 512 possible matchings and 128 distinct graphs. The unique matching that always changes closure is among the four yielding the genuine graph.

**FINITE-EXACT recovery from one higher order.** Fix the genuine four-site matching. The genuine *named* colored graphs at sizes five and six together uniquely recover the five-site matching, even after folding by converse. To check this, name each class by its least word in lexicographic chord-bit order (first chord is bit zero), also minimizing over converse when folding. The two invisible five-site orbits have shorter-word masks A={1,27,32,58} and B={9,19,40,50}, with the longest bit cleared. Altering either orbit changes the required shorter-coordinate partner G at size six.

| Altered five-site orbit(s) | Six-site shorter word y | Missing black line forced when e(y)=0 | Missing black line forced when e(y)=1 |
|---|---:|---|---|
| A | 1 | (1,10) | (1,25) |
| B | 17 | (2,12) | (2,29) |
| A and B | 1 | (1,10) | (1,25) |

The class names in the last two columns are six-site merged class keys. For each row use just the orbit of y under G and R. Its single free bit has the two choices displayed. Both require a line absent from the actual graph. The other 135 extension bits cannot remove a line contributed by this orbit. Thus a graph at a higher order can distinguish matchings which even the entire graph at their own order identifies. General recovery from one higher order remains open.

Replay `python3 socket_tournaments.py` in this folder. The script enumerates all five-site assignments, takes graph isomorphisms over all relabelings preserving both colored degrees, and independently tests the triangle and twin formulas. The cross-size test uses the inherited [class-key census](../metagraph_parallel_bundles_dyadic_nodes_20261130/replay.py). The complete small census fixes the earlier matching. The closed extension and invisibility formulas cover arbitrary sizes under their stated hypotheses.
