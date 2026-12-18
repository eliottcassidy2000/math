# Two exact high-distance ladders for fair quadratic checks

This is a marked extension of the [Petersen fault frontier](https://github.com/eliottcassidy2000/math/blob/8af692aed18ba3f0bda411d45a6a22f16bfa7860/research/project-zeros-petersen-mixed-fault-frontier-and-asymptotic-check-gap.md) and the [quadratic interpolation theorem](https://github.com/eliottcassidy2000/math/blob/126fa94e5690245da1cac8ec392b13acbdc27546/research/cauchy-petersen-fair-xor-collapse-and-quadratic-completeness.md). Bits are independently faulty. Fair means exactly five ones on the ten states. Old physical columns must be retained; repeated checks are allowed as independently faulty physical reports.

**Theorem.** The optimal total fair-bank lengths at required distance 10k and 10k−1 are respectively 18k and 18k−1. This holds for all k≥1 with five marked physical columns (balance omitted), and for k≥2 with all six. Subtract the number of kept physical columns to get the number of appended checks. All appended checks may be evaluated as quadratics in the original five bits. No results about the remaining residue classes or the full-bank k=1 case are needed.

Every column separates exactly 25 of the 45 state pairs, so distance d requires 25L≥45d. For odd d, at least 20 pairs have even distance and must clear d+1: the parity of Hamming distance is exactly the cut of row weight parities, which crosses at most 25 pairs. This strengthens the lower bound to 25L≥45d+20, yielding the exact stated lower endpoints.

## Pinning the physical marks inside an 18-check Paley block

Let Q be the nine nonzero squares in F19 and label the ten rows by the elements of F19 outside Q in increasing order:
     0,2,3,8,10,12,13,14,15,18.
The 18 columns are membership in Q+j for j=1,…,18. Every nonzero translate intersects Q in four points, so each column has five ones; each of the ten points occurs in nine translates, and every pair in four, so the distance is ten. The standard intersection count can also be checked by the 18 exact column masks (bit zero is the row at point 0):
     570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285.
The witness for the physical copy is important: in zero-based column indices take (0,3,6,8,15) and flip the second and third columns. Assign (V0,…,V4,W0,…,W4) to zero-based Paley rows (5,0,8,6,3,9,2,4,7,1). Here V_i={∞,i,i+1}, W_i={i,i+1,i+3}, and the selected columns are exactly bits 0 through 4. Thus concatenate k copies and preserve those five marks in the first copy. To get distance 10k−1 remove any unmarked column; each distance falls at most one.

For the six-mark version, relabel the ten rows by the cyclic permutation of the six projective coordinates induced by the coordinate permutation (0,1,2,3,4,∞) ↦ (∞,1,3,2,4,0), which preserves the ten triangles and swaps ∞ and 0. In the second copy, use the relabeling that makes bit ∞ one of that copy’s five selected physical columns. The other original five remain pinned in the first copy. Reorder these six designated columns to the front; keep appending unrestricted Paley blocks. Deleting an undesignated column proves the odd-distance endpoint.

This glues an independently faulted finite observer while retaining the exact old register. It does not upgrade the [Lean threshold-intersection identity](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M81603.lean#L21-L23) into a global arithmetic gluing law.