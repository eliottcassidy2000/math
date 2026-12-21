# The Farey return has three jumps, and an exact terminal cutoff

Continue the [Farey chamber bank](paley-torus-farey-chambers-all-even-endpoint-return-law.md). In a chamber (a/b,c/d) of Farey order k, let C be the circular ordering permutation of the marks 0 through k, in increasing order of fractional parts iα. The chamber read needs only the two denominators:
```
C(i) = i+b       if 0 ≤ i ≤ k−b
       i−d       if d ≤ i ≤ k
       i+b−d     otherwise.
```
The three domains are disjoint because b+d>k; the middle may be empty. The Hamilton return is F(i)=C(i)+1 mod (k+1). In particular one can test a chamber in O(k) integer operations without sorting any residues or evaluating its interior, and compute the entire component count if the return breaks.

Proof. The proposed map is a permutation by its image intervals: [b,k], [0,k−d], [k−d+1,b−1]. Write A=bα−a and B=c−dα, both positive. The three types advance clockwise by A, B, A+B, respectively. Each proposed displacement is at least the true next gap, and the sum of the proposed displacements is
```
(k−b+1) A + (k−d+1) B + (b+d−k−1)(A+B)
= d A + b B = bc−ad = 1.
```
Since the true gaps also sum to one, equality holds at every mark.

## Sharp terminal cutoff for even k=2m

The rightmost accepted Farey chamber is exactly
```
(1 − 1/m,  1 − 1/(m+1)).
```
Every chamber to its right fails, and its full return cycle type is known. Indeed for b=m,m+1,…,k−1 the fractions 1−1/b and 1−1/(b+1) are adjacent in Farey order k, by their determinant one and denominator sum greater than k. Put d=b+1. The middle strip has 2b−k sites and F fixes each of them. On the remaining sites it is one cycle: the low strip [0,k−b] and the high strip [b+1,k] interleave as 0,b+1,1,b+2,…,k,k−b,0 (if the high strip is empty, this is just the singleton at 0). Thus the nontrivial part has length 2(k−b)+1. At b=m this is k+1 and there are no fixed sites. As b increases the cycle loses two sites at a time, each becoming its own singleton. In the last chamber (1−1/k,1), C is the backward shift, so F is entirely fixed. This also fits the count at b=k.

Consequently the right cutoff is 2/3 at k=4, 3/4 at k=6, and 4/5 at k=8, with the same proof at every even endpoint. This resolves an entire terminal strip, not just a selection of sampled primes. The count is for the compressed return, whose components correspond to those of the full return by the [cut-at-marks proof](euler-directed-two-torus-three-cut-return-inverse-law.md); their individual lengths need not be the same upstairs.
