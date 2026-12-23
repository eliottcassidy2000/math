# Crypto-notes traversal 000064 — selector fibers connected after named relabeling, sharp threshold six

Session 131. [000064](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000064-key-agreement-from-planted-clique) title only. Independent pure graph theory.

## Main theorem (combining reconstruction with our neutral matching geometry)

For every n>=6 and every realizable monochromatic triangle bank B of a red/blue K_n coloring, **the entire fiber is connected under one-edge neutral flips, global red/blue complement, and vertex relabelings preserving the named bank B**. This is sharp: n=5 has a two-coloring bank disconnected even after these moves. In particular all the single-flip matching components of [063](https://github.com/eliottcassidy2000/math/commit/ee4d0153384a763ba152193eb99353103aeab0ab) form a single orbit under bank automorphisms and global color complement at n>=6. Every bank therefore has a common local matching-geometry type, even if the named fiber is disconnected.

Known starting point: Pouzet, Si Kaddour, Trotignon, *Claw-freeness, 3-homogeneous subsets of a graph and a reconstruction problem*, [Theorem 1.2/Lemma 2.2](https://arxiv.org/pdf/1309.1835), published [CDM 2011](https://cdm.ucalgary.ca/article/view/62075). Their symmetric-difference characterization says that for two red graphs G,G' with the same monochromatic triangle bank, U=G△G' is either an induced subgraph of Paley(9) or, after complementing one coloring if needed, a union of even cycles and paths. We use their necessary sign condition: in a triple whose U-status of two edges agree and differ from the third, the two agreeing edges must have opposite G colors. This criterion is also sufficient (immediate from whether a triangle has zero, one, two, three changed edges). The neutral-move interpretation below is the new combination, not a claim to have newly proved their graph classification.

### Path/cycle case (all n, no enumeration)

Within a path or even-cycle D component of U, G colors alternate along the edges: every adjacent pair is an induced path triple, and has opposite signs by the criterion above. For a path of at least three edges or a cycle of length at least six, all distance-two chords of D have one common G color h. Indeed for consecutive vertices v_i,v_(i+1),v_(i+2),v_(i+3), the two chords v_iv_(i+2) and v_(i+1)v_(i+3) are both non-U and each has color opposite to the distance-three chord v_iv_(i+3), by the sign criterion applied to two non-U edges. This proves equality around the path/cycle. Length-two paths have only one chord; length-one paths need no restriction.

Choose intermediate coloring C by changing whichever of the two alternating edge matchings of D is needed to make every D edge color opposite h (for a single edge either choice). For each edge in D, every third-vertex test has opposite other-edge colors in C: if the triangle contains one D edge the sign criterion already requires it; if it contains two D edges the second has uniform new color and the chord has h. Thus all D edges are individually flippable at C. Moving G→C uses one matching, C→G△D the other. Each changed edge is used just once and every intermediate state preserves B. For a four-cycle whose two diagonals have the SAME color the same argument works.

A four-cycle with OPPOSITE diagonal colors is the only distinct move needed. Transpose its two opposite vertices on one shore. Cycle edge colors alternate, so this exchanges all four colors, and diagonals retain their colors. For any external vertex the two transposed vertices have the same color to it, by two consecutive sign tests on the U cycle. The transposition therefore leaves all other edges unchanged. It preserves B since G and G△D have exactly the same bank by the triangle criterion (each triangle interacts with at most one D component). This is a named, not arbitrary, relabeling. Process other D components independently. A discordant-diagonal four-cycle genuinely requires leaving the neutral component: by 063 two matchings in one component can differ on a cycle only if its same-shore chord colors coincide. Thus for n>=10, where the Paley exception is impossible, the sparse difference itself gives an explicit connectivity certificate. Neutral flip distance when there is no discordant four-cycle is exactly |E(U)|, up to global complement.

### Exceptional Paley(9) case, n=6..9

Paley(9) is K3 square K3, the 3x3 rook graph. Exhaust all subsets of size n of its nine labeled sites. For each induced U, omit cases already handled by the path/cycle argument (either U or its complement max degree <=2; verified these are paths/even cycles). Deduplicate U vs complement for each standard labeling. Construct constraint graph on all edges of K_n: two edges sharing a vertex are joined iff they have the same U bit opposite to the third edge's bit. Valid G color assignments are exactly the bipartitions of this constraint graph (known Lemma 2.2, or the direct sign test). BFS its connected components, fix the component containing the first edge to one color, enumerate the independent phase choices. For every assignment check whether G and G△U are isomorphic or complement-isomorphic by exact degree-respecting backtracking. This stronger direct condition suffices, with the isomorphism automatically preserving B.

Exact counts: 
- n=6: 84 subsets, 66 exceptional masks up to complement (NOT an isomorphism census), 132 pairs; all 132 directly isomorphic up to complement.
- n=7: 36 subsets, 36 exceptional masks up to complement (NOT an isomorphism census), 72 pairs; all 72 directly isomorphic up to complement.
- n=8: 9 subsets, 9 exceptional masks up to complement (NOT an isomorphism census), 18 pairs; all 18 directly isomorphic up to complement.
- n=9: 1 subsets, 1 exceptional masks up to complement (NOT an isomorphism census), 2 pairs; all 2 directly isomorphic up to complement.
Independent check with neutral-flip BFS before isomorphism gave the same positive result. Every exception thus resolved and every n>=6 covered.

### Sharp failure n=5

On vertices 0..4 take red edge sets {03,14,23,24,34} and {03,04,13,14}. Both have exactly two monochromatic triples 012 and 234. Their degree multisets 1,1,2,3,3 and 0,2,2,2,2 are different even after complement, and neither has an individually flippable edge (direct opposite-row test). Hence neither its neutral component nor complement/relabel image reaches the other. The exception is the small induced rook family, not the path/cycle construction. Thus six is sharp for the full move theorem.

## Implications / historical connections

- [7–8–9 Paley/Collatz signed modular synthesis](https://github.com/eliottcassidy2000/math/commit/4aa526362954954e62f54e1da3f3a01fe56e7d77): 9 is the exact exceptional difference-carrier size in the published reconstruction theorem; the new flip-plus-relabel description disposes of all those exceptional cases from 6 upward.
- [October knight-torus C4×Paley(9) blocking](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31): a discordant C4 acts as the exact remaining partner-swap obstruction to local transport; its external rows agree on opposite vertices, explaining why a relabel can repair it.
- [Grounded rook graph products](https://github.com/eliottcassidy2000/math/commit/664a375e16ab5b0c3670635fa74f8fe7e431260b): finite exceptional branch is literally a 3x3 rook graph and the constraint graph uses named rows/columns rather than aggregate counts.

This gives a stronger uniform selector reconstruction dictionary for Erdős #151; every realizable bank has only one isomorphism class of matching-component geometry for n>=6, and its remaining labeled components differ only by automorphisms or global color complement. It does not claim existence of a selector in every graph or solve unrestricted #151.
