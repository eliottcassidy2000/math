# The two-color Gilbreath parity screen persists to r<k; five colors occur at r=k

Extend [Kaczynski's exterior two-color screen](https://github.com/eliottcassidy2000/math/blob/6fdaee4356184fe2ccab52ca20de87e6a262b069/research/gilbreath-pascal-defect-localization-near-dyadic-alias.md). Use the [pinned-wall strip](https://github.com/eliottcassidy2000/math/blob/3c3eb8e234a99e333c287c909e6d9cd8646590f2/research/gilbreath-dyadic-strip-sharp-width-and-first-overflow-bit.md) and let M=2^k−r be odd, with k>=3 and r odd positive. At the first possible ambiguous column, assume 1<=r<=k (when r=k below take k odd >=5). Both inverse parents are in column c=k+1. The right parent B is exactly 2M and the left parent A satisfies 2M<=A<=2^(k+1). Thus B has defect 2r and A defect at most 2r.

Mark the k+2 first-column leaves of the paired cone by 0,...,k+1. The notation Z below is the set of leaf positions whose actual values are zero rather than 2.

* For **all** r<k, Z is exactly one of {k+1} and {0,k+1}. The Rule 90 screen is still 100...001 or its complement. This enlarges the earlier small-defect restriction; no bound on the height of an all-plus upper region is needed.
* At the first threshold **r=k**, k odd >=5, the exact list of possible Z in the pinned **nonnegative integer** model is
      {k+1}, {0,k+1}, {1}, {k}, {0,k}.
  In Rule 90 coordinates these are two complementary pairs, with the second 1 at k+1 or k, and one unpaired color 110101...0. All five are attained by finite residue aliases with the wall pinned.

## An untruncated defect identity

Write D(r,j)=2^j−x(r,j). Inverse transport is x(r,j)=x(r,j−1) ± x(r+1,j−1). At any node its defect is the sum of the two parent defects, plus 2 times the subtracted parent if that node uses minus. These correction terms are nonnegative. Expand from the parent column c to column 1. With binary indicators z_i of first-column zeros, the two defects divided by 2 obey
    D_A/2 >= Σ_(i=0)^k binom(k,i) z_i,
    D_B/2 >= Σ_(i=0)^k binom(k,i) z_(i+1).
Furthermore equality holds in each line **modulo 2**, whether or not any higher comparison uses minus: at column ≥2 the subtracted off-wall parent is even, so its added defect is a multiple of four. This argument keeps the unconditional Pascal weights on the first column, even when the upper cone itself is not all-plus.

Any non-exterior position costs at least k in one line. For r<k all such positions vanish, and odd r in the right line forces the outside position k+1. For r=k≥5, only internal positions 1 and k have both adjacent weights <=k: at every other internal position at least one weight is >=binom(k,2)>k. They cannot both occur, since that appears with weight k+1 in the left line. An interior zero at 1 saturates A, forbids z_0, and parity in B forbids z_(k+1). An interior zero at k saturates B and again forbids z_(k+1), with z_0 optional. With no interior zeros, the original two choices remain. This proves the five-set list.

## Exact constructions and the residue screen

Start with the displayed first-column zeros and other leaves equal to 2. Use plus everywhere above them except possibly on the external right edge. On that edge, if the interior parent is maximal, the deficit at level h can be either its previous value d or 2^h−d. Thus every even deficit E through 2^h is available; work backward by d=min(E,2^h−E). Its column-one choice is E mod 4 (a leaf deficit of zero or two). For the exterior-only sets supply E=2r on the right, with the optional leftmost leaf already accounting for A. At the critical set {1}, supply the remaining E=2(k−1) on the exterior right: the boundary repair is fully completed in a cone of height <=k, which does not touch the leftmost B leaf, so its contribution is independent of the two units of defect already present at that leaf. At the critical set {k} and {0,k} take every upper comparison plus. In all cases 0<=D_A<=D_B=2r and the next cell can be chosen A−B or A+B; their residues match modulo M. Choose that cell at the terminal corner of the finite triangle to leave every other cell and the wall the same. These model tapes may have zero gaps; no prime realizability is asserted.

Over F2, the Pascal involution sends the first-column parity word 1+Σ_(i in Z)e_i to the relevant Rule 90 row of the actual prime half-gap parity, wherever the wall is already certified. The transformed all-ones word is e_0; the transformed e_0 is all ones. At odd k, the transform of e_k is e_k (since binom(k+1,k) is even), while the transform of e_1 alternates. This gives exactly the advertised two and five colors. The claims only screen first overflows on a *known* wall segment. No residue distribution for consecutive primes, future wall value, or Gilbreath proof follows.
