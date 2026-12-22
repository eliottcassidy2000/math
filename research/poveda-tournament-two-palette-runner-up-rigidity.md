# Exact runner-up two-palette tournament count and rigidity

December 22, 2026. Follow the [maximum theorem](https://github.com/eliottcassidy2000/math/commit/6e4deeba916ad780961b573efb2f9404bb534b2d). Write F(T) for the number of **unordered** partitions of a strong tournament into two transitive classes. These are precisely the two unavoidable-label palettes in the finite Poveda-inspired walk model. The maximizer is the cyclic triple with a transitive large shore, and its count is 2^(n-2)+1. The following establishes the runner-up upper bound and full equality geometry, not merely the lower family already observed.

**Theorem.** For every n>=5, the maximum of F(T) over nonmaximizing strong n-vertex tournaments is

    R_n = 3*2^(n-4)+2.

For n>=6 the maximizers of this restricted problem are exactly two nonisomorphic converse tournaments, described below. At n=5 the two descriptions give the same isomorphism class. These are rigid.

## 1. The missing induction inequality is a fixed-opposite-pair count

For any marked old pair a,b in a strong m-vertex tournament S, let O_S(a,b) count its valid two-palettes separating the pair, and E_S(a,b) count those putting it together. Fix a=0,b=1 to represent each separated unordered palette once. If some cyclic triangle of S does not contain both a,b, it imposes a constraint on the remaining m-2 free binary sites that eliminates exactly ONE QUARTER of all assignments:
- triangle with one anchor: forbids one particular assignment on two sites;
- triangle with no anchor: forbids the two monochromatic assignments on three sites.
Consequently O_S(a,b)<=3*2^(m-4). If no such triangle exists, every vertex outside a,b lies in some cyclic triangle (strong connectivity supplies a path from an out-neighbor to an in-neighbor, avoiding that vertex until its end). It must then form a cycle with a,b. All outside vertices have the same relations to the anchors, and their induced tournament is transitive, so S is the unique global maximizer. Therefore the bound on O holds for EVERY marked pair in every nonmaximizing strong S.

Now delete a vertex v leaving a strong S of size m=n-1, using the deletion lemma of the maximum proof. There is a cyclic triangle v,a,b. For separated old palettes v has at most two choices; for monochromatic ones it has at most one. Thus

    F(T) <= 2O+E = F(S)+O.

If S is nonmaximizing, induction gives F(S)<=R_m, and the preceding new bound supplies

    F(T) <= R_m+3*2^(m-4) = 3*2^(n-4)+2.

This pays the actual missing loss without assuming every old pair is monochromatic in some valid palette.

If S is maximizing, write its two singleton anchors a,b and transitive shore A of m-2 sites. A cyclic triangle through v using any other pair kills at least 2^(m-3) extensions by the exact monochromatic-pair counts from the maximum proof. If all new triangles use a,b then T itself is maximizing, which is excluded. Hence

    F(T)<=2(2^(m-2)+1)-2^(m-3)=R_n.

This also establishes the base n=5, since all strong size-four tournaments are maximizing.

## 2. Equality and the actual named orientations

First take a maximizing S and a nonmaximizing T reaching R_n. Among old pairs, two A vertices would lose 2^(m-3)+1 extensions, too many. Any old A/anchor pair loses exactly 2^(m-3). The sets of old palettes making different A/anchor pairs monochromatic are distinct subcubes of that same cardinality. The monochromatic {a,b} set is a separate one-palette assignment outside every such subcube. Thus attaining the bound requires precisely one new cyclic triangle whose old pair is one anchor and one chain vertex, and no other new triangle.

Now take a nonmaximizing S and suppose equality holds. Then F(S)=R_m, O_S(a,b)=3*2^(m-4), E_S(a,b)=2. In the proof of the O bound, attaining exactly three quarters means that every old cyclic triangle not containing both anchors must forbid the identical set of assignments on the m-2 free bits. Distinct triangles cannot do so: their forbidden predicates have different essential free-variable supports, or, with one anchor and the same two other vertices, opposite forbidden assignments for the two opposite anchor colors. Therefore exactly one old cyclic triangle tau fails to contain both anchors.

Every nonanchor not forming a cyclic triangle with a,b must occur in tau, since every vertex of a strong tournament lies in a triangle. Call these vertices nonbook vertices, and let h be their number. When the anchors have the same color, all book vertices are forced to the opposite color. If tau contains neither anchor, its count of valid assignments to the nonbook vertices for h=0,1,2,3 is respectively 0,1,3,6. If tau contains one anchor, the corresponding counts for h=0,1,2 are 1,2,3. Since E=2, the only case is h=1 with tau containing one anchor, the nonbook vertex and one book vertex.

Under opposite anchor colors the sole extra triangle forbids one assignment on two free bits. EVERY old pair other than {a,b} is monochromatic in at least one permitted opposite-anchor assignment: for the two constrained free bits use the common value opposite the forbidden one when necessary, otherwise assign the unconstrained bits directly. Thus any new triangle using another old pair would lose an extension counted in the upper bound and make it strict. All new triangles use {a,b}; the new vertex joins the book shore. The old unique extra triangle is preserved.

In either induction case equality therefore means: all cyclic triangles except one use a,b; all nonanchor vertices except one are book vertices, and the extra triangle contains one anchor, a book vertex, and the special nonbook vertex.

For explicit orientations take a→b and b→A→a, with A a transitive chain of n-3 book vertices; let w be the nonbook vertex. The subgraph on A plus w is transitive (no cyclic triangle away from both anchors), so w inserts at one position in the chain. Relative to anchors, w is top (w→a,b), bottom (a,b→w), or middle (a→w→b); the fourth possibility makes w a book vertex. For the top type the number of extra triangles is the number of chain vertices beating w; for bottom it is the number beaten by w. Thus top inserts just after the first chain vertex; bottom inserts just before the last. For a middle vertex every book vertex yields an extra triangle, at least two for n>=5, impossible. Top and bottom are converse tournaments. They indeed have exactly one extra triangle and attain R_n by the extension count.

For n>=6 the anchor pair lies in at least three triangles while any other pair lies in at most two, so is uniquely marked by the actual triangle data. Its orientation fixes both anchors, the unique nonbook vertex is fixed, and the transitive book shore is ordered, proving rigidity and distinguishing the top and bottom cases. At n=5, swapping to the other pair of vertices lying together in two cyclic triangles changes the top description into the bottom description; this can be read directly from A={u1,u2}, w bottom with w→u2. The alternative anchor pair is {a,u2} with u2→a, whose book shore is {b,w} and whose top nonbook vertex is u1. Rigidity follows since the numbers of cyclic triangles at individual vertices are 3,2,2,1,1; an automorphism preserves those fibers, and any tournament automorphism group has odd order.

This gives exactly the observed 8,14,26,50,... values. Labeled runner-up counts are n! at n=5 and 2n! for n>=6. The leading gap to the global maximum is 2^(n-4)-1. This is a theorem about the two-address decoder, not all tournaments' Hamiltonian path counts.

## Archive transfer mechanisms

- [Golden quintic two-clock image](https://github.com/eliottcassidy2000/math/commit/4d1bc205eb0e04f4447cc8fec403cb49a26bd644) identifies the two actual marked clocks and their common trace; here opposite and equal anchor palettes are the two separate clocks and the former pays the missing factor of 3/4.
- [Minimum marked divisor zero-board order](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591) forces a specific witness instead of merely counting ranks. Equality of the eliminated cylinder tests here identifies the unique extra triangle.
- [Petersen fourth-erasure threshold](https://github.com/eliottcassidy2000/math/commit/544bfd21dadee223027752fdd08346074cebd0d9) keeps distinct logical probes and physical copies separate. Here a new cyclic triangle can eliminate many palette extensions, so the induction reads its actual anchored assignment rather than assuming one lost extension.

Next: the third-largest two-palette count, or the full spectrum constrained by how many different marked nonbook triangle tests survive on the opposite-anchor fiber.
