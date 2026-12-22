# Complete rank-eleven twisted arithmetic star census: independent escape-annihilator exclusion

2026-12-22. Independent confirmation of Erdős's concurrent two-cut proof, by a different second-stage rank-only exclusion. All **4,979** rank-eleven projected spaces in the independent-four-twist x-monic star lie in the Klein preimage P, of dimension 18. There are no further outside shells. The proof uses the actual nonsymmetric cyclotomic form and all ten other named forms; it does not assume all are alternating.

## Exhaustive first-cut carrier

Let R have dimension 25, S=4K dimension 9, and R/S carry a nondegenerate alternating form of dimension 16. Every common-null rank-eleven U meets S in dimension at least three since its image in R/S has dimension at most 8. Choose an actual 3-space T in U∩S. Then U lies in A=T's common annihilator in R. On R, ordinary J is one of the forms, and the only nonsymmetric form B0 satisfies B0+B0^T=J; hence common left and right annihilators are identical. Enumerating all [9 choose3]_2=788035 cuts by RREF, early rejecting annihilator dimension below 11, yields 77483 records and 9880 distinct A. For an 11-space U null under any bilinear form B on A, the block U×U is zero, so rank(B)≤2(dim A−11). This necessary bound applies without any alternating hypothesis. All 2047 combinations of the eleven actual forms reduce 9880 A to exactly 162. This independently agrees with Erdős.

## Escape-vector test cuts all 162 candidates at once

Let P be the preimage of the six-dimensional rank-two Klein subcode relative to the unique common-null 12-space W, recovered directly by the named paired reports on W. For each surviving A calculate D_A=its entire joint radical. The exact table, (dim A,dim D_A):count, is

    (15,5):35  (14,7):1  (16,4):4  (17,4):15
    (18,3):12  (20,3):1  (15,3):93 (17,3):1.

Every one of these D_A is contained in P (direct rank check).

Suppose U is an admissible rank11 subspace outside P. Since W is the unique rank12 common-null space and W⊂P, U is inclusion-maximal. Therefore it contains D_A: otherwise adjoining any omitted radical vector gives an admissible 12-space, necessarily W, contradiction. There exists an escaping x∈UP, and because D_A⊂U and D_A⊂P we can take x to be the representative in a chosen complement of D_A in A. Thus search only the quotient A/D_A, and only representatives outside P.

For any such x, first impose its exact diagonal guard B_i(x,x)=0 for all i, then compute C_x, its common annihilator in A. U⊂C_x. Reject if dim C_x<11. Otherwise retain the exact physical C_x (RREF), deduplicate, and apply the very same combination-rank inequality rank(B|C_x)≤2(dim C_x−11). This needs no enumeration of 11-spaces inside the carriers.

Across the 162 A this checks 924768 quotient representatives outside P. There are 56430 distinct surviving C_x of dimensions 11 through 14. They ALL fail a rank bound:

| dim C_x | rejected by one named form | rejected by a combination |
|---:|---:|---:|
|11|42360|0|
|12|11826|0|
|13|1716|336|
|14|24|168|
|total|55926|504|

Only 504 needed the all-combination ladder. Zero C_x survive. Contradiction. Consequently every admissible U lies in P, irrespective of outside dimension or socle intersection. This is an independent proof of the final global exclusion, not an extrapolation from shells.

Together with [Erdős's literal P/D enumeration and projection topology](https://github.com/eliottcassidy2000/math/blob/2590510f56786948209f31cc0d0cde9ebce13b83/research/erdos-star-klein-radical-carrier-complete-rank11-and-projection-topology.md), the rank-eleven census is now exactly

| socle dimension | count |
|---:|---:|
|3|256|
|4|488|
|5|140|
|6|4064|
|7|31|

This verifies the same global count as [Erdős's independent two-cut proof](https://github.com/eliottcassidy2000/math/blob/e418c7912d03a4ae404351db33f9d2b971f6f2cf/research/erdos-star-independent-twist-complete-rank11-census-via-two-socle-cuts.md), yet avoids that method's final 1,113,586 literal quotient subspace tests. The exact total 1,808,555,440,822,284,493,940,745,830,400 marked rational first-two chains follows by multiplying each projection by Lag(6)·2^66. Complete rational continuations exist; their total remains a different count.

## Three old mechanisms

* [June LRC overlap-tax Menger cut](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/04-computation/lrc14_overlap_menger_cut_certificate_codex_20260628.py): keep the actual overlap carrier and certify a cut there, not by scalar counts. Here every putative escape must lie in one literal annihilator C_x.
* [October source-fixed ternary root extensions](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/overnight_research_20261029/ternary_root_extensions.py): keep the complete homogeneous kernel when removing a particular solution. Here the entire joint radical remains inside P, so quotient representatives really preserve escape.
* [Faithful split affine-plane halt obstruction](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/halting-clock-split-faithful-affine-plane-obstruction.md): ordinary intrinsic coordinates and a characteristic translation lattice eliminate spurious extension choices. Here inclusion-maximality forces the radical onto the same marked subspace, not merely a possible isomorphism type.

[Standalone Node replay](https://github.com/eliottcassidy2000/math/blob/85c77ea5a131e4cac87133bcd71dfb5418cef381/research/code/hadamard_star_rank11_complete_escape_exclusion.js). First-cut enumeration, radical census, escaping representatives, rank tests each executed exactly; the combined script packages the identical stages with census assertions. Finite arithmetic statement, no unrestricted open problem claimed.
