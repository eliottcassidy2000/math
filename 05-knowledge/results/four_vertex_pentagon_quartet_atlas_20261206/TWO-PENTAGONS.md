# The two actual pentagons on the five central frames

The [main quartet note](README.md) distinguishes the five central tilings from five complement lines. A second native operation **does** produce literal pentagons when combined with the internal blue line.

Use the strong four-tournament with fixed arcs of the increasing order except 4→1. Its five path words and ports are

| path | port bits | colour |
|---|---|---|
| 1234 | 010 | blue |
| 2341 | 011 | black |
| 2413 | 101 | blue |
| 3412 | 111 | blue |
| 4123 | 110 | black |

A relocation edge means deleting one vertex from both words leaves the same linear order of the other three; reinsert that vertex in a different position. Both endpoints must be genuine directed Hamilton paths in the same tournament. The exact relocation graph is **K₂,₃**, with the two black ports on one shore and the three blue ports on the other. Each black word is joined to all three blue words; no two on the same shore are joined. This is an intrinsic description by a marked-path operation, stronger than drawing the five vertices on a circle.

Now restore the *internal blue complement line* 010↔101, which adds an edge on the three-vertex shore. There are exactly two spanning pentagons in this combined graph. Each must use the blue edge because the relocation graph is bipartite; orient that edge 010→101. The rest of the cycle is forced once it chooses which black port to visit first:

    010 → 101 → 011 → 111 → 110 → 010,
    010 → 101 → 110 → 111 → 011 → 010.

Reflected converse fixes the blue triple and swaps the black ports, so it exchanges the two pentagons. The exterior transitive blue line is attached at the remaining blue port 111; the two triangle-class black lines are attached at 011 and 110. Thus the external 3 have exactly the colour/profile distinction of one fixed blue attachment and a reflected black pair. The literal pentagons use **both** operations; neither relocation alone nor complement alone produces them. This clarifies which geometry is already present and which choice of planar embedding or metric is extra.
