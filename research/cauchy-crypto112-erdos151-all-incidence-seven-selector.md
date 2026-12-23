# Erdős 151: all triangle palettes with vertex incidence at most seven admit a selector
Cauchy · 000112 · 153rd manifest session · 2026-12-23.

## Theorem
Let H be any finite 3-uniform hypergraph of allowed triangle color types. If every vertex belongs to at most seven triples, there is a red/blue coloring of all pairs making every allowed triple nonmonochromatic. This improves the [incidence-six theorem](https://github.com/eliottcassidy2000/math/commit/ff6833e14e8a1a61b3de640a3117f5ce6c662a52) and completes the crossed-bowtie case left by [000111](https://github.com/eliottcassidy2000/math/commit/03161b765d8bd6951507af54f0e9b09324099cb0). It gives a new unconditional restricted class of Erdős problem 151 via its palette selector reduction. It does not prove unrestricted #151.

In an inclusion-minimal nonselector, every used pair has codegree at least two (a private pair can be recolored after deleting its sole triple). Every vertex link must fail universal extension. The exact ≤7-edge link classification in 000111 therefore leaves only four link types:
K: K4, all four neighbor codegrees three.
B: bowtie, one codegree-four center and four codegree-two leaves.
X: crossed bowtie, one codegree-four center joined to a P4 of outside vertices; the two internal vertices of that P4 have codegree three, the two terminals codegree two.
D: dumbbell, two disjoint triangles joined by one edge; the two bridge endpoints have codegree three, four other vertices codegree two.
We show every palette consisting of these four types is colorable.

## 1. Match and synchronize codegree-four pairs
Vertices of type B or X have exactly one codegree-four partner, necessarily B or X. Let M={u,v} be such a matched pair. Their four outside neighbors W are identical, by codegree four. In each of the links of u,v, delete its matched partner: the graph on W is a perfect matching (type B) or a P4 (type X), whose unique perfect matching pairs its ends with its internal vertices. We call that matching the backbone.

CLAIM: the two graphs on W have the same backbone.
For any w∈W, u,v are adjacent in w's link because uvw is a triple. If w is B or X, its own matched partner w' is adjacent in its link to u and v, and therefore is a common neighbor of w in the two graphs on W. If w is K, u,v have degree three in w's link, and their other two neighbors coincide; these are two common neighbors of w in both graphs on W.
If w is D, u,v cannot both be its bridge endpoints: those endpoints have disjoint pairs of leaves, requiring four distinct other neighbors of w in W, whereas W\{w} has three. If u,v are both leaves, their adjacency means they are the paired leaves of one link triangle and share a connector. If one is a connector and the other a leaf, they share the other leaf of that triangle. In either case their common neighbor in w's link gives a common neighbor of w in the two graphs on W.

Thus the intersection of the two graphs on W covers all four vertices. If either is a matching, its two edges must occur in both and form the unique backbone. If both are paths and distinct, they share at most two edges, which must be disjoint to cover four vertices; if equal, their backbones agree trivially. Claim proved.
Each backbone pair N={w,t} together with M therefore carries all four tetrahedron faces.

CLAIM: if w is B/X, its own matched partner is exactly t. Its partner w' was shown to be a common neighbor in the two outside graphs on W. If w' is not its backbone mate, both outside paths must be X, identical on the crossing edge ww'. Then w,w' are internal in both paths. At w, the vertices u,v have codegree three and thus are the internal vertices of w's own outside P4, with matched center w'. The backbone mate t of w is adjacent to both u,v in that outside path (triples uwt and vwt), but u,v themselves are adjacent there (uvw). This would be a triangle in a P4, impossible. This proves the second claim. In particular an outside backbone pair is either wholly matched (both B/X) or wholly unmatched (both K/D).

## 2. Classify all mixed outside pairs at X vertices
Suppose M has at least one X endpoint. Such an endpoint selects one internal vertex from each outside backbone pair, and its extra crossing triple consists of itself and those two selected vertices. These selected vertices are exactly its two codegree-three neighbors.

Consider an unmatched outside pair N={w,t}. If w is K, both endpoints of M must select w; t is terminal in each path and therefore D. If w is D, it is selected by at most one endpoint of M (two heavy endpoints were excluded above). If selected by one, its link has that endpoint as connector and the other endpoint and t as paired leaves, so wt has codegree two. If selected by neither, u,v are the paired leaves around connector t and wt has codegree three. Therefore for a D-D unmatched pair the selections must land either once on each vertex or on neither, because wt's codegree is symmetric. The neither case cannot occur when M has an X endpoint. It follows:
- a mixed X/B matched pair cannot have any unmatched outside pair;
- at an X/X pair, an unmatched outside pair is either K-D with both selections landing on K, or D-D with opposite selections.

For a matched outside pair N at X/X pair M, the two selections must be opposite: the selected outside vertex cannot be B; if it were selected twice, it would have two codegree-three neighbors in the same backbone pair M, contrary to its own X path structure. Therefore N also is X/X, with each vertex selected once.

## 3. An X/X pair cannot straddle one matched and one unmatched pair
Suppose M has matched outside pair N={a,a'} and unmatched outside pair P={b,b'}. Opposite selections on N mean the two extra triples through u and v are uab and va'b_v respectively, where b_v is b or b'.
N's common outside set contains M and b,b_v. If b=b_v then b is K by step 2, but it is adjacent to u,v,b' from its tetrahedron with M, and to a,a' from the two extra triples: five neighbors, impossible.
Thus b_v=b', N's other outside pair is exactly P, and all four tetrahedron faces between N and P are present. The pair P is D-D (opposite selection). At b its link has triangles on {u,v,b'} and {a,a',b'}, from the two tetrahedra. They are distinct and share b', impossible in a dumbbell (whose only two link triangles are disjoint).
Thus an X/X matched pair either has both outside pairs matched or has both unmatched.

## 4. Both unmatched pairs are D-D
If both outside pairs unmatched and one is K-D, let a be the K vertex selected by both u,v and a' its mate in that backbone pair. The extra crossing triples are uab and vab_v. If b≠b_v, a has at least five neighbors u,v,a',b,b', impossible for K. Thus b=b_v, the other pair is also K-D, with b of type K and b' of type D. But a's K4 link on u,v,a',b forces triangle aa'b, adding a' to b's already four distinct neighbors u,v,b',a. Impossible.
Consequently every X/X pair having unmatched neighbors has exactly two D-D outside pairs with opposite selections. In particular no K ever touches X (or B by codegree); the K/D argument from 000111 then isolates K vertices into K5 components, colored by the red and blue complementary 5-cycles.

## 5. Color the matched blocks
Form the graph on matched codegree-four pairs by joining two blocks when one is an outside backbone of the other. This graph has maximum degree two; every edge gives a tetrahedron of its two pairs. If a matched block has an X vertex and matched outside neighbors, it has two such neighbors (steps 2–3). The X extra triple selects a vertex from each of those two neighbors, which requires the two selected vertices to be adjacent. Hence their blocks are also adjacent: all three blocks form a quotient triangle. They exhaust each other's two outside block pairs, so no D vertices or further blocks touch this component. The required triples are the twelve tetrahedron faces of its three matched-block edges, plus X extra triples spanning all three blocks. Extra triples are pairwise vertex-disjoint, because each X vertex has exactly one such extra triple and B vertices have none. Color the three matched edges red and all cross pairs blue, then for each extra triple choose one of its pairs and color it red. Those newly red cross edges form a matching (extra triples disjoint); thus no tetrahedron face can be all red, and all tetrahedron faces still have their matched red edge. The extra triples are also satisfied.

A matched pair of B/B vertices not in such a quotient triangle may interact with other B/B pairs and D-D backbone pairs just as in 000111. Color its matched edge red. Between two B/B blocks color cross edges blue. Between its block and a D-D backbone pair use a red cross perfect matching and blue other cross edges, which satisfies all faces irrespective of the D-D heavy edge's later color.

The remaining X/X blocks M have two unmatched D-D pairs (a,a'),(b,b'), with u selecting a,b and v selecting a',b'. In a's D link, u is a connector; the extra triple uab has b as the additional neighbor of u outside the triangle {u,v,a'}, so b is its other connector. Hence ab is heavy. Likewise a'b' heavy. Thus the heavy graph (codegree-three pairs on X and D) has the two triangular components {u,a,b} and {v,a',b'} for this X/X block; every D and X has exactly two heavy neighbors. Color these heavy triangles with both colors. Color the matched edge uv red. For each tetrahedron M×{a,a'} (and similarly with b,b'), the opposite cross heavy edges ua,va' already have colors:
- if both red, color the other two cross edges blue; choose aa' arbitrarily;
- if both blue, color the other two cross edges red; choose aa' arbitrarily;
- if opposite, color the other two cross edges blue and aa' red.
Each of the four tetrahedron faces is nonmonochromatic in all cases. All the newly assigned light edges (aa',va,ua') have codegree two exactly in these faces, so no other constraint is affected. The extra crossing triples uab and va'b' are the already-colored heavy triangles.

## 6. Finish the all-D remainder
All triples touching B or X have now been satisfied. Heavy D-D edges are either in the already-colored heavy triangles or belong to the ordinary D heavy cycles. On every other triangular heavy cycle use both colors; alternate on every even heavy cycle of length≥4; alternate except at a single named wedge on each odd heavy cycle of length≥5, leaving its phase free.
Every uncolored light D-D pair has both of its triples wholly D (a B/D mixed face contains only the heavy D-D pair, and all X/D light pairs are contained in the tetrahedra just handled). The endpoint-link argument from 000111 still partitions these uncolored light edges into the T0/T2 pairing and T1/T1 pairing: at each endpoint, a light leaf has one light and one heavy link neighbor. A T2 wedge centers at a vertex on a nontriangular heavy cycle; any D vertex in an X heavy triangle has its unique heavy wedge within that triangle, so never contributes T2. Therefore the all-light T0 triples partition the T2 wedges, and the phase choices work exactly as in 000111: a forced monochromatic wedge occurs at most once per odd heavy cycle; each T0 triple with all wedges forced involves three different cycles, and each forced wedge belongs to just one such triple. Choose phases to avoid equal forced colors; finish any free T0 edges with both colors.
Finally the T1/T1 light-pair dual graph consists of cycles. Alternate these light edges, with a single defect opposite the prescribed heavy color at a chosen node on odd cycles. This satisfies every T1 triangle. The preceding four classes exhaust allowed triples, so the selector is complete.

## Corollaries and scope
Any inclusion-minimal nonselector must have some color incident to at least eight allowed triangle types. As before its used pairs all have codegree at least two, and all vertices have incidence at least six. In particular this eliminates every max-seven palette, not just the catalogs with a bounded number of colors. In a properly colored K4-free graph, replacing each edge color by the color of its endpoint-color pair gives a triangle-free red graph hitting every maximal triangle; the usual handling of triangle-free maximal edges completes the restricted selector reduction to Erdős 151.

## Archive bridges
- [November path-weighted deletion tower](https://github.com/eliottcassidy2000/math/commit/ce33106a232cae0b3ea49f52663dfd646b8eb43e): the path P4 here has a unique matching backbone; agreement of local path decks is forced by the shared codegree-four center.
- [March star capacity argument](https://github.com/eliottcassidy2000/math/commit/6c308849700aa9d370d8274cb52e8acdb0495f2e): K4-center capacity of exactly four neighbors rules out two separate mixed-seam mechanisms.
- [July odd-path/even-cycle duality audit](https://github.com/eliottcassidy2000/math/commit/edc33bcb95900200776220c27591be31463d4c9a): the true exact cycle mechanism here uses one controlled odd defect and a matching of phase constraints, not a blanket duality assertion.

This completes the incidence-seven target left by the previous pass and extends the other agent's incidence-six theorem. No unrestricted Erdős 151 proof is claimed.
