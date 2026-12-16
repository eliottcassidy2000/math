# Four adaptive trits repair the three stack quotients

[Euler's census](https://github.com/eliottcassidy2000/math/blob/7ebc29b818b377e7fbfe8b2b3f6d2aeafe3736c5/research/sudoku-tiling-two-reports-full-defect-stack.md) gives 169 joint visible reports for the fine states of one stack, with fibers of sizes one, two, and four. Suppose all three columns in each stack have already been read in that common 20-report gauge. What is the additional budget to recover every actual column multiset? The additional reports allowed here are pooled additive polynomials modulo 27, as in the [unconditional eighteen-report reconstruction](https://github.com/eliottcassidy2000/math/blob/da5923cd24252e770efad2a1d7ccb33ec1a3abf7/research/sudoku-full-shadow-reconstruction-eighteen-fixed-trits.md).

**Theorem.** For prescribed stack report fibers of sizes 2^t_1,2^t_2,2^t_3, put t=t_1+t_2+t_3. Exactly t additional fixed trits, or ceil(t log_3 2) additional adaptive trits, are necessary and sufficient. In particular the worst case is **six fixed versus four adaptive**. Fixed means that after seeing the coarse data one chooses a single bank, with no further feedback.

## The quotient fibers are affine cubes in the actual additive probe space

Use the normalized mod-27 fault indicator and high-digit first moment per residue and column. As in the full reconstruction theorem, every additional physical report is affine in these coordinates; on a fixed coarse fiber the fault indicators are already determined. A singleton is a point, and a doubleton is automatically an affine binary line with a nonzero direction.

A quadruple has all three residues active, with their 11 marks in one common column. The two other columns have marks 01 and 10 in every residue. Reflection swaps those two marks in the first two residues together. Complement, when applied in those two columns together, swaps them in all three residues. Composing complement with reflection therefore swaps them **only in the third residue**. The resulting two independent toggles change disjoint sets of additive coordinates, so the quadruple is a genuine affine binary square over F_3, not just a four-point set. The two coordinates are read by normalizing an appropriate high-digit first-moment query on a changed residue in one of the two columns.

Since the stacks have disjoint supports, their product fiber is x_0+Σ_i e_i v_i with e_i∈{0,1}, and the v_i are linearly independent. Every vector in their full F_3-span is a difference of actual fine states, as any ternary coefficient is a difference of two bits. Hence any fixed bank needs t trits and querying one marked first moment per direction suffices.

## Three binary direction marks in two adaptive trits

For three bits e_1,e_2,e_3, first read s=e_1+e_2+e_3 mod 3. If s=0, the bits are all zero or all one; read e_1. Otherwise there is a unique one (s=1) or a unique zero (s=2). In either case, read e_2+2e_3 to locate the exceptional position. All these are affine combinations of available integer-polynomial reports, with the known fiber baseline removed.

Apply that two-read scheme to groups of three and read any leftover bits individually. For t=0,1,2,3,4,5,6 this takes 0,1,2,2,3,4,4 queries respectively, equal to the information lower bound ceil(log_3 2^t). The hardest fiber has a quadruple in each of three stacks and is realized by independent physical row-and-box edits. This explains why the local fourfold ambiguity has a sharp repair that does not follow just from counting 169 reports.
