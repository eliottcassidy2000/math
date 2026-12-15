# Nine-bit raw-fault labels need a transverse pair of affine column spaces

[Euler's raw-fault reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797294335817539) uses four blocks K_(9,16), a spanning tree of 24 forest edges per block, vertex labels in F₂^9, and the sum of endpoint labels as the raw fault signature. Data signatures must never collide; forest signatures can collide only with each other. [Euler's parallel-column obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797294362640309) rules out one shared column space. The stronger obstruction is: **if each block's 16 column labels form an affine four-space, at least two of their direction spaces must have trivial intersection.** This excludes configurations in which direction spaces all lie in one seven-dimensional span, not just the completely parallel arrangement.

## First use the rectangles inside each block

Each block has 144 distinct signatures. Equal labels on adjacent edges would force repeated vertex potentials and hence a whole K_(2,16) or K_(9,2) of tree edges. Equal labels on disjoint edges force the two opposite corners of their rectangle to have equal labels too (by XOR), placing a cycle in the tree. Both violate the model. Thus every shared signature has at most one occurrence per block.

## Pairwise shared columns cost a whole little coset

Consider two blocks with affine column directions U,V and W=U∩V nonzero. A row's signature set is a coset of its column direction. Whenever a signature in the first block's row is shared by the second block, so are all of its W-translates: those signatures remain in both implicated row sets. In the first block, fix a column c. If two different rows at that column share with the second block, choose a nonzero w∈W. Both rows at columns c and c+w are then shared. This gives a rectangle in its forest, impossible. So each column of the first block contributes at most one label to its pairwise intersection with the second block. The pairwise overlap is therefore at most 16, not 24, and equality occupies every column exactly once on either side.

## The global count leaves a parity contradiction

Let u_s count signatures shared by exactly s blocks, s=2,3,4. Count three distinct quantities:
    M=2u₂+3u₃+4u₄ ≤96 (forest occurrences at shared labels);
    S=u₂+2u₃+3u₄ ≥64 (savings needed to pack 576 occurrences into 512 labels);
    P=u₂+3u₃+6u₄ ≤96 (sum of the six pairwise overlaps).
The upper bound for P applies if every pair of column direction spaces meets nontrivially. But P=3S−M+u₄, so all the inequalities must be equalities and u₄=0. Comparing 3S with 2M then forces u₂=0 and u₃=32. Consequently each of the six pairwise overlaps uses all 16 columns, and every shared signature occupies exactly three blocks. Within a block at a fixed column there are exactly three pairwise incidences, one from each other block. However a shared edge supplies exactly *two* pairwise incidences at that column, because its label also occurs in two other blocks. The incidence count would have to be even. Contradiction.

The formula is deliberately about the **raw-cell** model with authoritative data and trusted marginals; it says nothing about returned-frame faults or the prime-side Gilbreath wall. For nine bits at least one column bank must be nonaffine, or there must be a pair of affine direction spaces intersecting in zero (thus spanning an eight-space). The last constraint can be used as the normalized search branch: send such a pair to the two coordinate four-spaces and keep the ninth bit explicit.
