# Exact one-lie Hamming windows for fixed even-pool banks

Extend the [noiseless even-pool cutoff](slab-all-pair-hidden-coordinate-even-query-zero-sum-code.md). Let r≥3, L=2^r−1, M=2^(L−r). For even n, one wrong answer requires exactly L fixed comparisons in each of these windows:

* name only: M/2 < n ≤ M, excluding n=M−2;
* name and global reversal: M/4 < n ≤ M/2, excluding n=M/2−2.

These results are on the even-pool model. Where that model comes from the odd-half-weight slab, restrict to n≡2 mod 4. The excluded sizes are not claimed impossible at length L; the Hamming subcode construction below does not settle them.

## The missing-neighbor bound

For a binary distance-three code C of even length q, the disjoint radius-one balls have q|C| leaves, each a neighbor y of its center c. Among the other q−1 neighbors of y, none is a codeword and none is in the ball of c. Any other ball meeting those neighbors has its center z at Hamming distance two from y, and covers exactly two of those neighbors. Since q−1 is odd, at least one neighbor is a hole, outside all balls. Each hole can account for at most q leaves. Therefore the number of holes is at least |C|, and (q+2)|C|≤2^q.

Apply this at q=L−1. Since L+1=2^r, it gives |C|≤M/2. Shorter codes can be padded for the bound; padding need not give new physical queries. An unsigned bank needs n codewords, while a signed bank needs 2n, including the complement of each name word. This proves the L lower bounds in both windows.

## Even-query constructions at the Hamming rung

The length-L binary Hamming code H is the kernel of the parity-check matrix with every nonzero r-bit column once. Thus |H|=M and distance≥3. The all-ones vector belongs to H since the sum of all nonzero columns is zero.

For the unsigned case choose n members of H with XOR zero. For the signed case choose n elements of H/<ones> with XOR zero, then lift them to H. The sum of the lifts is 0 or ones; in the latter case complement one lift. The selected lifts now have XOR zero, and their complements give 2n distinct distance-three codewords. In either case each row defines an even pool.

A binary vector space of size 2^h has an even XOR-zero subset of any size from four through 2^h, except 2^h−2. Use a union of affine planes for multiples of four. For sizes 2 mod 4, take {1,2,3,4,8,12} in a four-dimensional flat and add planes outside the flat; use its complement for size 2^h−6. The small h≤3 cases follow by inspection or the same plane construction. These are the exact same zero-XOR pieces as in the noiseless argument.

In the signed case choose the lifts to avoid constant rows: each constant condition excludes at most two of the 2^(n−1) possible even-parity lifts after fixing their XOR (equivalently, the valid choices of flips form an affine parity class). For n in the signed window, 2^(n−1)>2L, including r=3 where n=8. In the unsigned model the deletion argument ensures no constant rows. Distinct nontrivial pools are not required, since each pool can be queried on fresh edges. In the actual slab with n≥6, a pool of size 2j has binom(2j,j)binom(n−2j,n/2−j)/4 physical copies. Since binom(2a,a)≥2^a for a≥1, this is at least 2^(n/2−2). For n=10 or larger in the windows this is at least L (for r=3 use n≥10; for r≥4 use n>M/4 and M≥2048, with M growing as 2^(2^r−1−r)). The exceptional small physical n=6, if applicable, is not needed because it is excluded in the signed window and below the unsigned window. Thus no physical edge is reused.

The result is a fixed one-lie window, not an exact noisy formula at every n.
