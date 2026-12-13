# Erdős #600: a sharp degree threshold for rewiring two distant roots

This is a same-order repair test for the cap-one to cap-two step, not a solution of [Erdős #600](https://www.erdosproblems.com/600). The input is the [distance-three panel](https://github.com/eliottcassidy2000/abstract-structures/commit/3427096f2695ff7c7dc4f797e65485272eddc0bb) and the [old-wedge retirement ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/a399ead7f81cfa92b14353c94699b4553bfb1ae8).

## The exact marked ledger

Every edge of G has exactly one triangle. Let x,y be at distance at least three and put A=N(x), B=N(y), F=G[A,B] (only cross edges). On each shore the old edges are a perfect matching: a leaf v has mate m(v), from the unique page of its spoke. Every edge of F has its unique old page strictly outside the shores and roots: a witness in either shore would be one endpoint's mate, granting the mate edge a second page. The edge triples supporting distinct cross edges are therefore edge-disjoint, even when external witnesses coincide.

Keep all mate edges. Add edges only from roots to leaves, never xy. Allow arbitrary old-edge deletion elsewhere, including old spokes. A leaf's final root set S_v must be nonempty and S_v∩S_m(v) nonempty, since new pages for the old mate edge can only use x or y. Let D be the leaves using both roots and K⊂F the deleted cross edges. Every deleted cross edge costs the entire old triangle: its two exterior arms cannot acquire a new page (their exterior endpoint has no edge to a root). Thus the gain is at most |D|−3|K|.

More exactly, if no other extraneous deletions are chosen, the final graph is legal if and only if these three checks hold:
1. The mate intersection is nonempty on each pair.
2. For v and r∈S_v, the quantity 1_{r∈S_m(v)} + |{w: vw∈F−K and r∈S_w}| is 1 or 2.
3. No edge of F−K has both ends in D.

The third check uses the retained old page. Other old edges have unchanged pages once the triangle of every deleted cross edge is removed. This proves sufficiency, with gain exactly |D|−3|K|. Other old deletions can remove the old page of a retained cross edge, but then both exterior arms must be deleted. The upper bound below does not assume the third check in that larger menu.

## Degree-four obstruction, even with loose deletions

For v∈D, sum its two spoke page counts. The mate contributes |S_m(v)|, and each retained cross neighbor contributes at least one. Hence
d_K(v) ≥ d_F(v)−4+|S_m(v)|.
In particular, if F has minimum degree four, every doubled leaf needs a cross deletion. One deletion covers at most two doubled leaves, so the gain is at most |D|−3 ceil(|D|/2), strictly negative when D is nonempty. With D empty the gain is nonpositive as well. More generally 2|K| ≥ Σ_{v∈D}(d_F(v)−3)+2P, where P is the number of mate pairs doubled at both ends. For minimum degree three with no deletions, every doubled leaf has cross degree exactly three, has a singleton mate, and its three cross neighbors are singletons with a 1+2 split of their two root labels. Thus double assignments need not move in whole mate pairs.

## Sharpness at degree three

Take two twelve-leaf shores, with mates i and i XOR 1 on each. Write A leaves as ai and B leaves as bj. On each shore call indices 0–5 red and 6–11 blue. First let F consist of all opposite-color same-parity pairs across the shores. Delete a0--b6 and a6--b0, and add a0--b0 and a6--b6. F is still 3-regular and no leaf sees both members of a mate pair: each vertex sees a fixed parity in each block, including after this switch. Give every cross edge its own private exterior witness, and attach each original root to its own shore. These are all the old pages.

Now assign each leaf to its labeled root, except a0 belongs to both. Its red spoke has its mate and b0; its blue spoke has b8 and b10. Every other spoke has its mate and at most one cross neighbor of the same root label. This rewire gains one edge, and leaves every old mate edge and every old cross triangle intact. An adjacency replay counted 144 one-page edges before, then 134 one-page and 11 two-page edges after, on 62 vertices. Disjoint copies give any prescribed gain in this model.

The clean cover of bounded-gap extremizers forces degree at least three, not four. This test identifies a concrete next question: can the forced degree-three leaves be arranged in compatible 1+2 stripes across a large panel? If not, profitable repairs must edit the mate rows or add exterior connections rather than just change root memberships.
