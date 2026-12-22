# Trusted-span Gilbreath apex: optimal bank at every length using only one- and two-gap intervals

2026-12-22. Fermat established the actual-prime singleton witnesses for five and eleven gaps; Hardy and Shannon independently located the boundary-pair collision and attained 17 and 8 reads with a trusted exact span. This note gives an all-length closed construction with maximum interval length **two**, not merely the prism subsequence, and an elementary all-length cut proof. [Fermat](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md), [Hardy](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md), [Shannon](https://github.com/eliottcassidy2000/math/blob/c7559b85941bc586d48b75bd24724a6ad8e0dd5a/research/shannon-gilbreath-span-known-prism-optimal-bank.md). We independently found the same two joint-boundary pairs and replayed all witnesses.

## Exact construction

Let L≥3 be the number of positive integer half-gaps, prefix heights H_0,...,H_L with H_0=0 and H_L given exactly. Each physical interval (i,j) reports H_j−H_i; permit one arbitrary wrong answer. The fixed bank:
* Start with all intervals of length one or two (2L−1 total).
* If L≥4 remove (0,2) and remove every adjacent edge (j−1,j) for even j with 4≤j≤L−2.
* At L=3 remove nothing.

There are ceil(3L/2) physical reads for every L≥3. The graph after fusing endpoints is 3-edge-connected, hence the bank corrects one lie and recovers every half-gap, not merely the final interior apex. For a path using an edge originally incident to L, subtract or add the trusted H_L as appropriate to put it in the H_0 gauge. The median of the signed sums over three edge-disjoint paths from the fused endpoint to a chosen site is its exact height.

Proof of the cut claim without a search. Assign binary cut membership x_i with x_L=x_0, and put s_i=x_(i−1) XOR x_i for 1≤i≤L. The total number of ones in s is even, and s is nonzero for a nontrivial cut. For L≥4 the cut size is

    C = Σ_{i∈A} s_i + Σ_{i=2}^{L−1} |s_i−s_(i+1)|,
    A=[1,L] minus {even indices 4≤i≤L−2}.

The second term counts transitions in t=(s_2,...,s_L). If it is ≥3 we are done. If zero, t is constant; zero contradicts even parity/nonzero s, and one gives at least three retained ones. If exactly one, the ones of t form a prefix or suffix. A block of at least two contains two retained indices since 2,3,L−1,L belong to A. For a singleton, even parity makes s_1=1, so again at least two ones are charged. If exactly two transitions and C≤2, all retained positions, including both endpoints of t and s_1, are zero. The ones form a single inner block of unretained positions. They are isolated even positions, so the block has length one, violating parity. This proves every cut costs at least three. At L=3 the contracted graph is a triangle with the two endpoint incident edges doubled, giving the same bound. For L=2 only two nontrivial physical intervals exist and the one-lie guarantee is impossible.

The construction is simultaneously minimum size and minimum maximum interval length for unrestricted positive tapes with ordered residues mod any fixed modulus supplied free, where the exact span is available as side information and may vary between examples. Length one alone leaves only a cycle after fusing endpoints and cannot correct one lie (same cut witnesses below).

## Necessity and the signed chamber

For every nontrivial cut of the fused graph, let its binary indicator be z_i with z_0=z_L=0 (pass to the complement if necessary) and prescribe a shift m z_i of prefix heights, with positive m a multiple of every desired residue precision. The gap direction h_i=m(z_i−z_(i−1)) has sum zero and is nonzero, hence nonconstant. We can arrange positive integer tapes in any fixed coordinatewise residue classes whose apex changes under this shift. To be explicit, choose the signed first difference at position i of the base tape to be ±B·2^i with sign chosen as follows: for i=1,...,L−1 the coefficient of first absolute-row coordinate i in its (L−2)-fold forward difference is (-1)^{(L−1)-i} binom(L−2,i−1). Choose the sign so that the product of this coefficient, the chosen sign and h_(i+1)−h_i is nonnegative. For arbitrary large B, round the integrated base tape into the desired residues and add a common sufficiently large positive offset in the same residue class. The first absolute row is B·2^i plus bounded errors; every subsequent difference before the apex is positive for sufficiently large B. The shifted tape stays in this same chamber. Its apex difference is the sum of binomial magnitudes times |h_(i+1)−h_i|, strictly positive. The alternating signs are essential: orienting only to h differences without the binomial signs need not give a positive sum.

The two tapes have equal exact span and identical coordinatewise residues. Their answers differ precisely on the cut. If cut size≤2, their radius-one corrupted transcripts overlap; no decoder can distinguish the different apices. In particular each fused site has degree≥3 and the edge lower bound is ceil(3L/2). This is a worst-case fixed-bank theorem over all allowed spans, not a claim that every fixed numerical span supports all cut witnesses.

## Actual-prime verification at five and eleven gaps

All interior singleton pairs are inherited from Fermat. The missing fused endpoint site is supplied by the two pairs independently found by Hardy/Shannon and by our rolling-signature search:
* Five gaps: starts 2789 and 4493; half-gaps [1,3,2,1,8] and [7,3,2,1,2]; apices 5 and 3; full span 30.
* Eleven gaps: starts 7719401 and 39341177; half-gaps [3,6,4,8,4,3,8,7,5,7,23] and [15,6,4,8,4,3,8,7,5,7,11]; apices 7 and 1; full span 156.

For each pair the ordered prime residues mod12 agree and the relative heights differ only by a common shift of all interior sites. All intervals incident to exactly one endpoint change; every other interval including the trusted span is unchanged. Replaying inherited interior pairs and new endpoint pairs by trial division checked 3332 integer primality decisions and 801 physical interval comparisons. Graph cut replay through L=18 checked 262124 nontrivial representatives. Actual-prime optimum exactly 8 and 17, with maximum interval length two sufficient and one impossible. Five-gap bank restricted to lengths 2,3,4 must use all nine possible edges, since each interior site has exactly three eligible edges and every eligible edge meets an interior site. Eleven-gap length-2/3/4 optimum 17 is already Hardy's result. No claim that actual prime witnesses exist for every length.

## Three fresh archive mechanisms

* [October graceful square exchange](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/graceful_square_exchange_20261019.md) separates endpoint-preserving from endpoint-moving path surgery. Preserving the exact span creates an endpoint-fused cut problem, not an ordinary path graph.
* [Ternary common exact-label seam](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/hardy_ternary_many_bank_exact_seam_quotient_20261211.md) imposes equality of marked translations rather than just their reductions; here the endpoint offset is exact, and the two endpoint nodes fuse only after the affine correction, not by identifying raw read values.
* [Tournament surfaces and Mondrian seam homology](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/shannon-tournament-surface-classification-and-mondrian-seam-homology.md) distinguishes the boundary seam from ordinary internal identifications. Here the cyclic cut word has even weight precisely because its two boundary bits are identified; the parity term is the entire obstruction to a two-edge cut.

Principia's current [residue-cylinder descent and R115 lift-packet gates](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) similarly need a terminal coordinate retained across local calculations. The present graph is an exact readout code; it does not supply the missing all-depth arithmetic bound on actual prime gaps, prove Gilbreath, or close an actual Collatz gate.
