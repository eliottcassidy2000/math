# Connected cubic frames saturate the claw bound at unbounded deficiency

For a triangle-free cubic frame H on n vertices, let k=n−2ν(H) be its maximum-matching deficiency and A the maximum isolated-center insertion gain at cap two in the line graph L(H). Its [line-graph dictionary](https://github.com/eliottcassidy2000/math/blob/46e3a5edf7958a9200bc94c36aebb5e60af8f610/research/erdos600_single_center_hardness_connected_degree_eight_and_line_graph_dictionary_20261214.md) makes A the largest edge count of a selected union of paths (at least two edges), cycles and claws. The [cubic matching bounds](https://github.com/eliottcassidy2000/math/blob/4d32ba2e53eda6d22b5fc4856e2e005bd6b3c484/research/erdos600_cubic_frame_path_cycle_repair_exact_matching_deficiency_20261214.md) give ceil(k/4)≤n−A≤k/2. The right-hand endpoint is exact without claws, and the left-hand endpoint was attained by one connected claw example or disjoint copies.

**Result.** For every integer t≥1 there is a **connected** triangle-free cubic frame on n=62t−16 vertices with **k=4t and A=n−t**. The optimum without claws is n−2t. Thus the factor two separating the two repair costs survives connectedness and unbounded matching deficiency simultaneously. This is a line-graph repair result, not an asymptotic Erdős #600 extremal gap.

## Module at t=1

Use a seven-cycle on vertices 0,1,…,6, with chords 1–4, 2–5, 3–6. Vertex 0 is the two-valent port, all others are cubic. There are no triangles: the chords are a matching and each has cyclic distance three. The seven-cycle is a selected spanning cycle, and the three chords match the six nonport vertices.

Start with a claw. Attach two disjoint copies of this lobe by their ports to each of its three leaves. This is a connected cubic 46-vertex module. Select the claw and all six cycles. For a matching, take all lobe chords and match each claw leaf to just one of its two ports. Exactly the claw center and three unused ports remain unmatched.

## The splice that keeps both certificates

Take two distinct current connected components and an unused lobe in each. Delete edge 0–1 in each of their **selected cycles**. If the broken edges are a–b and c–d, insert the two two-edge paths a–x–d and c–y–b with fresh middle vertices x,y. Attach a fresh seven-vertex lobe at each of x and y by its port. This uses 16 new vertices. Existing degrees remain three; the new middle vertices each have two cross-path neighbors and one private port. No triangle is added, since the two old components were disjoint and neither new middle vertex is adjacent to the other. The two selected cycles merge into one cycle, and we select the cycles of the two new lobes. All previous claws remain untouched. All old matching edges remain, because the cuts used only cycle edges. Match x and y to their private ports and keep the new lobe chords.

Chain t modules using t−1 splices, choosing distinct untouched lobes of a middle module for its two splices. We obtain n=46t+16(t−1) and a legal selected packing with all vertices covered and exactly t noncycle components (the claws). It has n−t edges.

To certify k exactly, remove the three leaves of every original claw and all the middle splice vertices. The removed set has size 3t+2(t−1)=5t−2. The remaining odd components are precisely t isolated claw centers, 6t original lobes (a cut lobe stays connected along its other six cycle edges), and 2(t−1) new lobes. There are 9t−2 such components. Any matching leaves at least the difference 4t unmatched, since each of the marked boundary vertices can match into at most one odd component. The explicit matching already misses exactly 4t. The universal bound then forces A≤n−t, completing equality.

The operation connects the physical frame without connecting the odd components seen after deletion of the marked boundary. Every splice adds two boundary vertices and two odd components, so neither the Tutte deficiency nor the cost in selected claw components changes. The marked construction and matching were checked for t=1,…,25, through order 1,534.
