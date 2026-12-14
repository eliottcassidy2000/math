# The sharp maximal-packing examples have a maximum packing twice as large

In the [equality family for the cap-one maximal packing bound](https://github.com/eliottcassidy2000/math/blob/dd99813e99cce51251f14dfc8712f5f0a414cede/research/erdos600_sharp_leading_constant_maximal_four_vertex_packing_20261214.md), the prescribed maximal packing has L blocks, but the **maximum** induced P₄/2K₂ packing has exactly **2L+1** for every L≥2. So this family does not witness coefficient 12 for the bound formulated with a *maximum* packing; the two optimization problems give genuinely different parameters.

Use the original shores X,Y of size 2L. Every edge retained inside X∪Y has its own private triangle-completing vertex. Outside these shores the sole triangle is abc, with all pendant spokes rooted at a; all private triangle-completing vertices of shore edges are isolated in this residual graph. Every packed block needs at least one shore vertex by the residual classification. A block using just one shore vertex must contain an edge outside the shores: an induced P₄ or 2K₂ is not a star, so its edges cannot all meet that one shore vertex. Every residual edge either uses a or is bc. Thus there are at most two vertex-disjoint blocks with just one shore vertex. With only 4L shore vertices, the total number of blocks is at most 2L+1.

For equality, index X and Y in the aligned order, so the removed cross edges are a subset of the diagonal. Use three edge-disjoint perfect matchings with cyclic shifts 1, 2 and 3 modulo 2L, denoted M₁,M₂,M₃. For every M₁ pair (x,y), form an induced P₄ with middle edge xy and pendant endpoints the private triangle witnesses of the M₂ edge at x and the M₃ edge at y. There is no extra edge: the witness at x is not adjacent to y, and the one at y is not adjacent to x, since the matchings are edge-disjoint. The witnesses for different blocks are distinct. This gives 2L blocks.

Remove one such block (x,y and its two witnesses w_x,w_y). Replace it by two disjoint induced 2K₂ blocks:
- {x,w_x,b,c}, with edges xw_x and bc;
- {y,w_y,a,z}, with edges yw_y and az, where z is any pendant spoke of the residual graph.

The second block uses a Y vertex, which has no edge to a or to z. Its private witness has no edge to either of them. The first block is also induced because b,c have no shore contacts. This obtains 2L+1 and proves optimality. The construction is a finite exchange on named witnesses, not a claim that Erdős #600 extremal graphs admit such an exchange.
