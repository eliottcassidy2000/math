# Crypto-notes traversal 000063 — general matching-component theorem for monochromatic triangle fibers

Session 130. [000063](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000063-lpn-lwe-reduction-toolkit) title only. Independent pure graph theory.

## Main theorem: global, all n>=5

Fix **any** bank of monochromatic triangles in a red/blue coloring of K_n. Join two colorings if a single edge flip preserves that bank. For n>=5, **every connected component of this flip graph is exactly the matching graph of a disjoint union of complete bipartite graphs**. The size bound is sharp; on a component there exists a center coloring with individual flippable graph F, such that every state is obtained uniquely by flipping one matching M of F, and its individually flippable edges are exactly M together with the edges of F disjoint from all endpoints of M. Transitions add or remove one matching edge. This extends [062](https://github.com/eliottcassidy2000/math/commit/28d58db853d94109fd4c42fe14f417d588dbb43b), which established the local theorem generally and global theorem for all sharp eight-color #151 fibers.

### Proof

Use signs ±1 on edges. The local theorem 062 shows uv flippable iff rows u and v are opposite at every third vertex, and each nontrivial component of the flippable graph is monochromatic complete bipartite. A matching of original flippable edges always gives a valid simultaneous change. Edges disjoint from an individual flipped edge retain their flippability status; the flipped edge remains flippable.

**Lemma:** if a flippable edge uv has any adjacent flippable edge, flipping uv cannot introduce ANY new flippable edge. Say the neighbor is uw (the case at v symmetric); their common sign is c and vw has sign -c. After flipping uv, any new flippable edge must touch u or v, and has sign -c since adjacent flippable edges always share a sign. If ux is new with x distinct from u,v,w, then ux=-c, and the original flippability of uw gives wx=c. But new flippability of ux at w would require wx=-c, contradiction. If vx is new, vx=-c; original flippability of uv gives ux=c, and of uw gives wx=-c; new flippability of vx at w would require wx=c. Finally candidate uw cannot be flippable after the flip because its sign is c, and candidate vw cannot because rows v,w coincide at any vertex outside u,v,w (by two original opposite-row relations). Such a vertex exists for n>=4. This proves the lemma.

Choose a center s in the given finite flip component maximizing number of individually flippable edges, and call its flippable graph F. Every *single* flip from s introduces no new flippable edge: if edge has an F neighbor use lemma; if isolated, no old F edge is lost, so any new edge would contradict maximality.

Now let M be ANY matching in F, with s_M obtained by flipping M simultaneously. All edges of M are flippable at s_M (remove one); every edge of F disjoint from M is still flippable. Any other edge of F is adjacent to a flipped edge with original sign c; it retains its own original sign c while the flipped edge is now -c. Adjacent flippable edges have equal sign, so that edge is no longer flippable.

Suppose a new flippable edge g=xy outside F appears at s_M:
- Neither endpoint matched: their rows never changed, impossible.
- Exactly one endpoint matched, by e: g's criterion depends only on flips at x,y, so g would already be flippable after e alone. Impossible by center maximality and lemma.
- Both endpoints matched, by distinct e=xu and f=yv. The criterion depends only on flips e,f. If e,f belong to the SAME F component, they originally have a common sign c. Since g was not in that complete bipartite F component, x,y lie on the same shore. Their rows coincide at every external vertex (two opposite-row comparisons through an opposite-shore vertex). With n>=5 choose a vertex outside x,y,u,v. Rows there remain equal even after both flips, impossible.
- If e,f belong to DIFFERENT F components, after either single flip no new edges and all edges in the other component remain. If one component has more than one edge, flip its edge SECOND: it still has an adjacent flippable edge, so lemma forbids any new g. Therefore both e and f must be isolated in F. Flipping both loses no F edges and leaves every edge of F flippable. Any new edge would strictly exceed center's maximum flippable count, contradiction.

Cases exhaust endpoints. Thus the exact flippable graph at s_M is M plus untouched F edges, for every matching M. States in this matching family are closed under allowed single-edge transitions, are connected to s, and are distinct. Hence they equal precisely the full original connected component.

## Exact diameter and size, all n

If F has blocks K_(p_i,q_i), the component size is product_i sum_r C(p_i,r)C(q_i,r)r!, and the flip distance between states M,M' is |M△M'| (remove conflicting edges first, then add). The largest component size at n is
`sum_r C(floor(n/2),r) C(ceil(n/2),r) r!`.
Proof: all disjoint bipartite blocks embed into a common bipartite graph K_(sum p,sum q), then add isolated vertices on either shore. Matching count increases under adding edges; for a fixed total p+q, C(p,r)C(q,r) is maximized by balanced shores by comparing p→p+1,q→q−1 when p<q−1. Achieved by coloring each shore internally red and between shores blue; all cross edges individually flippable, all inside nonflippable for n>=5. Largest sizes n=5,6,7,8 are 13,34,73,209. This upper bound is on one connected component, not necessarily the sum of several components of the same hole bank.

At a center after matching M, only original blocks K1,1 may have edges flipped if the resulting state is still a maximum-flippability center: if an original edge has an F neighbor, flipping it removes that neighbor (not itself in M). Thus all maximum centers differ by a subset of isolated original edges, giving a canonical matching dictionary up to toggling isolated factors.

Complement exchanges distinct full components, since it changes every edge, not a matching. Consequently quotient by global color complement has exactly the same component description. Threshold n>=5 is sharp: on four vertices the empty monochromatic bank has an 18-state full component (9 modulo complement), whereas any local flippable graph has at most four edges and at most 7 matchings. Start with red matching 03,12 and blue complement K2,2. After flipping a second matching across the bipartition new individual moves can appear between vertices of the same former shore: no fifth vertex remains to distinguish their equal rows.

## Independent exhaustive replay

Enumerate all complement-normalized colorings for n=4..7. Opposite-row criterion supplies every legal individual flip, so BFS of the full coloring cube computes all fixed-bank neutral components without explicitly computing banks. For each component choose state of maximum flippable degree, enumerate all matching flips and compare exact state sets.
- n=4: 32 colorings, 12 components, 5 nontrivial, largest 9, 1 failures.
- n=5: 512 colorings, 252 components, 75 nontrivial, largest 13, 0 failures.
- n=6: 16384 colorings, 10084 components, 2881 nontrivial, largest 34, 0 failures.
- n=7: 1048576 colorings, 754912 components, 168595 nontrivial, largest 73, 0 failures.
Only n4 obstruction. General proof above needs no computation.

## Archive and open-problem relevance

- [Reversed-tree/flipped-matching phase banks](https://github.com/eliottcassidy2000/math/commit/a6f92cd927a07ecf3d9b303ca288c8d9c3abac30): global state graph exactly matchings, not just one layer's count; a general phase dictionary.
- [Fixed-margin near-regular flip distance by matching frozen components](https://github.com/eliottcassidy2000/math/commit/d9e01d3eca705b4c4c76776e4d94c3fb2e630ea5): distance here is a literal symmetric difference of named matchings, distinct from the prior score-only transport.
- [Matching flips, Petersen spectrum, arithmetic walls](https://github.com/eliottcassidy2000/math/commit/840b21301952ed72a74556772c810f88d55b4380): the exceptional n4→5 transition is a rigorous fifth-observer effect. It gives a concrete instance of the user's repeated 3→5 and marked symmetry theme.

For Erdős #151, the uniform triangle color-template compiler now has a full all-n connected-component geometry: it can optimize safe reconfigurations within each component using ordinary matching methods. A global selector may still require choosing among distinct components, and this does not yet prove the conjecture for arbitrary graphs. 
