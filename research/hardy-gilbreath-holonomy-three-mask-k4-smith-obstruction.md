# Three K₄ masks can be pairwise independent but share a two-torsion obstruction

[Heraclitus’s two-mask theorem](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) gives independence when the overlap is a forest. This does not extend from all pairwise overlaps to mutual independence: on K₄ it fails even when the three signed cycle rows are linearly independent over Q. The obstruction is an integral Smith factor of exactly two.

Use a finite abelian group A both for uniform independent edge labels and as the regular translation palette. Orient an edge from its smaller endpoint to its larger. Consider the Hamilton cycles 1234, 1243, 1324 as the three masks. Every pair of masks shares just a matching of two edges. Gauge the three labels at vertex 1 to zero and name the remaining labels x,y,z on 23,24,34. They are still independent uniform labels. Then the three closure equations are

`x+z=0, y−z=0, −x+y=0.`

Their row matrix has unit entries, a unit 2×2 minor and determinant of magnitude 2, hence Smith factors 1,1,2. Each event has probability 1/|A| and each pair has probability 1/|A|² in every finite abelian group. All three occur exactly when x=y=−z and 2z=0, so their joint probability is |A[2]|/|A|³. The corresponding coloring count on each connected mask is |A| times its closure indicator. In particular the masks are mutually independent exactly for odd-order A. Over A=Z/2 the three closure bits are pairwise independent, but the number of failures is always even. This is vertex-minimal among simple graphs: on at most three vertices there is at most one cycle, so if pairwise overlaps are forests, at most one mask has a nonconstant regular-palette count.

## Exact test for any bank of masks

Take an integral cycle basis from a spanning forest of each mask and stack the signed cycle rows into one integer matrix M. Let L be the total row count, s=rank_Q M, and d₁,…,d_s the positive Smith factors. Simultaneous compatibility means that the closure values M·labels all vanish: any such label system permits exactly |A|^(component count) colorings in each mask, and otherwise none. Since integral unimodular changes act bijectively on powers of A, the probability of all closures is

`|A|^(−s) ∏_i |A[d_i]|.`

The product of the marginal probabilities is |A|^(−L), as the integral cycle basis of any one mask extends the tree gauge. For nontrivial A the joint closure indicators are therefore mutually independent exactly when s=L and all d_i are coprime to the exponent of A. Necessity follows from the probability of all closures. Sufficiency follows because the entire closure map is then surjective and sends uniform inputs to independent uniform output coordinates; group them by mask. Over every finite abelian A simultaneously, the condition is full row rank with saturated row span. This gives a literal translation from mask dependence to the same distinction as [the two marked tilings’ integral seam obstruction](https://github.com/eliottcassidy2000/math/commit/9ee5fc27a8c9aebfdaad09a2d17977c1333cc4e7): rational rank and an integral invariant factor answer different questions.

An independent enumeration of all (x,y,z) for cyclic moduli 2 through 9 checked the three one-mask and three two-mask counts as well as the joint count (two assignments at even moduli, one at odd). These are model correlations, not estimates for prime adjacency or a proof of the Gilbreath leading wall.
