# Covering designs give the exact preservation threshold for sparse verifier joins

The [radius-s sparse join](https://github.com/eliottcassidy2000/math/blob/19d3b17e425e3ebc482b08b21d676a43fb04708f/research/singleton-sparse-join-sharp-radius-defect-threshold.md) installs every s-block change and preserves every cover with defect below 2s. One can instead choose larger, fewer groups of blocks. The exact invariant is not the largest group size or their total number; it is their **covering strength**.

Let r disjoint local families be closed under taking complements. Fix a base support in each block. For each mask M in a prescribed family of subsets of the r blocks, install every union obtained by arbitrary replacements inside M and none outside M, and add their complements. Always include the base and its complement. Let w be the largest integer such that every w-set of blocks is contained in at least one chosen mask (w=0 is allowed). Then:

- Every installed-support cover of level k and total cost 2k+d with d<2w covers the full product at the same level.
- If w<r, there is a local family and a specific installed-support cover of defect exactly 2w that fails on the full product.

Thus w is a sharp universal threshold; the assertion is about preserving a given cover, not about whether that cover is optimal.

## Proof

Let the base have weight k+a, where 0≤a≤d. In each block define u_i as its base weight minus its minimum available support weight, a nonnegative integer. If a< w and Σu_i>a, a witness needs at most a+1≤w blocks: choose positive u_i, stopping as soon as their sum exceeds a, and each chosen contribution is at least one. There is a mask containing these blocks; set its other entries to the base and these entries to a minimizing support. Its installed weight is then below k, contradiction. Consequently the full-product minimum is at least k when a<w. The same argument applies to the complementary base, replacing a by d−a, since complements of installed unions allow the same masks relative to that base. If d<2w, one of the two slack parameters is below w.

For sharpness choose a set T of w+1 blocks contained in no mask. Give each block the four nonnegative multiplicities (0,2,2−u_i,u_i), where u_i=1 on T and 0 elsewhere. Choose as base {1,2}, as alternative {1,3}, and install both local complements. Each base is of weight 2 and its alternatives range from 2−u_i to 2+u_i. Set k=2r−w, so the total cost 4r is 2k+2w. No mask can touch more than w of T, and every installed support lies in [k,k+2w]. But minimizing simultaneously on all T has full-product weight k−1. This includes the w=0 case.

## Exact small banks from projective geometry

For preserving all defects d≤3 it suffices and is necessary that every pair be contained in a mask. If masks have at most b blocks, each covers at most binomial(b,2) block pairs, so at least binomial(r,2)/binomial(b,2) masks are required. For r=7, b=3, the seven Fano lines meet this lower bound. Each noncollinear triple gives a defect-four failure witness by the theorem. Thus one does not need to test all 21 separate two-block masks. This is sharp for the *number of masks*; replacing two blocks and replacing three blocks can have different costs if the local support lists have different sizes.

More generally a projective plane of order Q gives r=Q²+Q+1 blocks and the same number of masks of size Q+1, attaining the pair-counting lower bound. For preserving defects up to 2w−1 with masks of size b, the exact mask problem is the ordinary covering design problem: pick b-sets covering all w-sets. This realizes the triangle/Fano incidence idea as an actual sparse testing guarantee, not an equality of counts by analogy.

The model is a complementary multicover with repeatable probes. It does not supply an ordinary cyclic Rule 30 offset bank or an arithmetic height bound.
