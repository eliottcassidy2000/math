# A sixteen-vertex tournament that recurses from the strong four-card

This develops the [four-card atlas](README.md), the [two native pentagons](TWO-PENTAGONS.md) and their [order-four slot return](NEMENYI-COHERENCE.md). It separates two kinds of fractal composition and tests which marked operations survive. The inherited [1–5–4–5–1 project](../session250_sixteen_20261110/SYNTHESIS.md) had an explicitly provisional three-vertex digraph interpretation. Nothing here changes that provenance or identifies its bins with the sixteen actual vertices below.

## 1. Two grids on the same sixteen addresses

Use addresses \((i,j)\in\mathbb F_4^2\), four blocks according to \(i\).

- **An edge atlas, allowing every tournament.** The four vertical lines and sixteen nonvertical lines give twenty four-cards. Each pair lies on exactly one such line, so all twenty cards may be oriented independently. This is the [earlier F4 atlas](README.md) at its first nontrivial scale. Six bits per line gives the full 120-bit tournament.
- **A recursive tournament, allowing quotient moves.** Use one four-tournament \(Q\) on the block labels and arbitrary child tournaments \(A,B,C,D\) within the blocks. Direct every edge between two different blocks as dictated by \(Q\). Now every nonvertical line induces the *same* \(Q\), with block labels retained: there is one shared outer card and four independently chosen inner cards. This costs only thirty independent bits, fifteen if a named Hamilton spine is fixed in every card. The two descriptions have very different extension freedoms.

Both generalize: lines in \(\mathbb F_4^d\) give a complete pair cover, while a depth-\(d\) recursive substitution tree carries \((4^d-1)/3\) inner nodes, each with six independent local bits. The latter signals actual modules; a general tournament does not have these quotient modules.

## 2. The strong four-card is a three-cycle with one slot doubled

Use the strong \(S\) with increasing arcs except \(4\to1\), and fixed path \(1234\). Its middle vertices \(\{2,3\}\) are a transitive module. Thus the literal tournament
\[
 S[A,B,C,D] = C_3[A,\ B\to C,\ D].
\]
In particular the recursive grammar needing all four-card types needs only ordered joins and directed three-cycle substitutions: transitive four-cards are ordered joins of singletons, the two chiral types are an ordered join of a triangle and a singleton in either order, and the strong case is the displayed doubled slot. This is a four-child surface for two compositional primitives, not a universal grammar for tournaments.

For any child four-card with \(h\) Hamilton paths write \(q_j\) for the number of ordered covers by \(j\) nonempty directed paths. Then
\[
(q_1,q_2,q_3,q_4)=(h,\,12+2h,\,36,\,24),\qquad h\in\{1,3,5\}.
\]
For the two-cover count, write \(t\) for the number of directed triangles. A three-vertex path and a singleton contribute \(2(4+2t)\); two edges contribute \(2\cdot3\). Since \(h=1+2t\) at size four this gives the stated formula. A three-cover selects one of the six directed edges and orders the three paths; a four-cover just orders four singletons. The two chiral types have identical unmarked covers, though they do not have identical named continuation.

Replace \(q_j\) by \(P_r=\sum_j\binom rj q_j\) when empty slots are permitted. An ordered join multiplies \(P_r\), since a path slot concatenates its two restrictions. Thus for \(B\to C\) recover its \(q_j\) by binomial inversion of \(P_r(B)P_r(C)\). For the outer directed triangle, project each Hamilton path to its word of maximal block runs. This word follows cyclically, so its three visit numbers are \(r\) or \(r+1\), with \(r\ge1\). If all three equal \(r\), any of three starting blocks works; if one or two are \(r+1\), the start is forced. Each pattern contributes the product of the corresponding three \(q_j\) readings. This is the [older exact run substitution](../session188_structural_bridges_20261104/quartic_cover_transfer/PROOF.md) specialized to the strong four-card; if counting ordered covers instead of one path, use the same run prescription on each ordered slot. It composes at arbitrary depth without assuming a Hamilton path stays in a block once.

For the marked \(16\)-vertex \(S[S,S,S,S]\), the count is **428,789,169**. Only \(5^5=3,125\) paths are block-contiguous: choose one of five quotient paths and one of five paths for each child. The other 428,786,044 paths leave and revisit blocks. The replay checks the full count independently by subset DP. It also computes the 81 choices of four child counts \(1,3,5\), giving 36 distinct totals: interchanging \(A,D\) or \(B,C\) independently preserves the count, and the 36 resulting profile orbits give distinct totals here. This is not an isomorphism count or an all-order separation claim.

## 3. The pentagon return really can be carried one digit up

Restrict initially to the marked block-contiguous charts. An inner relocation changes the named Hamilton path in one module while fixing its exterior. An inner blue complements its off-spine arcs only. Outer relocation relocates whole blocks; outer blue reverses the *complete* bipartite arc sets corresponding to the three free quotient arcs. These are operations on the sixteen actual vertices. An outer blue holds the slots fixed but changes the quotient. It is **not** a single native full-board complement. All the displayed operations carry actual Hamilton marked paths in this chart.

Return around a local pentagon with the transport convention of the prior note. With all four child frames identical at the base, an outer return rotates the four block slots by \(\rho=(1\,2\,4\,3)\) and leaves the inner coordinate alone. An inner return at just one marked block rotates by \(\rho\) there and nowhere else. Conjugating the inner return by the outer one moves it among the four blocks, so the generated address group is \(C_4^4\rtimes C_4\), with the outer generator cyclically permuting its four factors.

Take the inner return at one block and then the outer rotation. Each time a slot completes four steps, it has visited that one block exactly once and picked up one inner turn. Thus the fourth power of the combined move is a simultaneous inner turn in all blocks. The combined move is an **actual 16-cycle of marked addresses** in the lifted operation diagram. At depth \(d\) the same construction gives a \(4^d\)-cycle: perform the depth-\((d-1)\) carry in the distinguished block and then do the outer turn. After four iterations each block has picked up the previous carry once. It is not an automorphism of a single ordinary tournament. In particular a finite tournament cannot admit an involution fixing its orientation: an exchanged pair would reverse its own edge. The marked loop transport is what can have even order.

## 4. The native blue move is where the quotient loses its grip

On the concatenated sixteen-vertex spine, the single native full-board blue move reverses every off-spine arc. It therefore reverses, between consecutive blocks, **15 of the 16** arcs, saving the actual connecting arc from the last slot to the first. The recursive block blue keeps or reverses *all* 16 uniformly. On each consecutive pair of blocks the native blue leaves a single nonuniform seam; consequently those four labelled sets are no longer modules of the output. Each seam distinguishes its one touched slot from every other slot in its block.

For \(S[S,S,S,S]\) this does more than spoil the chosen partition: the native-blue output is **indecomposable**, with count **530,378,225**. To certify indecomposability, start from each pair and repeatedly add every outside vertex that distinguishes two included vertices. Every module containing the pair must contain each added vertex, and the stabilized set is itself a module. The replay shows all 120 closures expand to all sixteen vertices. Since every four-card has the ordered-join/three-cycle decomposition above, no tree of four-card substitutions can rebuild this prime output. Its independent line cards still assemble it, as promised in §1.

The ordered-cover profile also can't predict that blue move. Change only the first child's **marked strong chart** from free-chord mask 010 to 101 (bits in the 13,14,24 order). The ordinary input type and all four profiles are the same, so its H is still 428,789,169. Now the single native blue gives **530,777,403**. This isolates the information needed across a seam: the port positions and named arcs, not another statistic of the unmarked count. In the full exhaustive check of the \(8^5=32,768\) normalized labelled chart tuples, 4,572 native-blue outputs are indecomposable; this counts input chart tuples, not isomorphism classes or an all-depth primeness theorem.

**The reusable split:** ordered path covers suffice to recurse on honest modules; slot transport suffices to recurse on the marked pentagon chart; the single native blue can demand both plus the actual seam contacts. That is why a move can grow beyond the four-card substitution grammar while still being described by the four-card atlas. It does not prove a universal Hamiltonian count selector.

[Replay of the counts, closures and address cycle](sixteen-lift-replay.js).
