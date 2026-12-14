# Exact odd-cell budgets from one measured prime antidiagonal

**Parity theorem, with an actual-prime finite audit; not an all-order height bound.** [Hadamard's odd-cell transport](https://github.com/eliottcassidy2000/math/commit/9bc990f74f768f4e9ce3f1d16a622052e545d97f) lower-bounds a later band from a measured earlier band by dividing its weight by a Lucas mask size. [Euler's anchor grid](https://github.com/eliottcassidy2000/abstract-structures/commit/4770ab836a3c1813ba1d9947296fea8206240ee9) makes the resulting certificate cover every rank in a finite prime interval. Keeping the **word** instead of its weight gives the exact worst case over all future residue extensions. It needs just one measured parity antidiagonal. The two operations are a triangular signed inverse for the affine equation and a weighted dyadic decoder for its homogeneous part.

## Exact all-completions minimum

Let b_i be the mod-four ending bits, and c^(n)_d = Delta^d b_(n−d) the marked antidiagonal. Fix the old prefix through n. For a later endpoint n+h and an interval of depths [A,n+h] with 0≤A≤n, write y=(c^(n+h)_A,...,c^(n+h)_(n+h)) and c=(c^(n)_A,...,c^(n)_n). The admissible y are **exactly** the solutions of
```
                       (1+shift)^h y = c.
```
Necessity is the transport identity. For sufficiency, solve for the unseen entries y_(A−1),...,y_0 in that order to enforce the corresponding old equations; the coefficient of y_d in the equation for c_d is one. The full Pascal transform relating endpoint bits to full antidiagonal is unitriangular and invertible; applying it recovers an extended bit tape with precisely the old prefix. This is a statement about binary endings of possible odd-integer extensions, not about which are consecutive primes.

Now let L be the length of c and Q the least power of two ≥h (h=0 is trivial). A particular solution is y*=(0^h,v), where in the first L coefficients
```
          v(x) = (1+x)^(-h)c(x)
               = (1+x)^(Q−h)c(x)/(1+x^Q)       over F₂.
```
Indeed the coefficient of v_i in the i-th forward equation is one, and the preceding coefficients of v enter with the reversed Pascal row, which is symmetric. Compute the numerator by one XOR shift for each set bit of Q−h and the denominator by cumulative XOR at stride Q. Do not use a circular inversion: this is an inverse on the finite linear prefix.

The remaining choice is s=y XOR y* in the order-h Pascal kernel. Any such word extends to a Q-periodic kernel word, since the monic recurrence determines its continuation and (1+shift)^Q=1+shift^Q. To minimize the weight of y, for each phase i mod Q tally the two costs of choosing s_i=0 or 1 (they are the count of 1s or 0s in y* on that phase). Decode these costs using [Gauss's weighted halving](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f) and [the earlier weighted raw decoder](https://github.com/eliottcassidy2000/math/commit/e9ca57768224425146e18ce703a136ab1c88ba2f). At a split in halves, if h≤Q/2 the second half must repeat the first; otherwise the XOR of the halves lies in the shorter kernel of order h−Q/2 and the first half itself is free. Sum costs in the first case; minimize over the free bit at each site in the second. Backtracking gives a minimizing future band, which by the preceding sufficiency is realized by some ending extension. Freezing marked sites or pricing odds nonuniformly can be handled by rebasing these same local costs. Thus this is an exact affine distance, and not a generic counting inequality.

The cost is O(L(1+popcount(Q−h))+Q) additions/comparisons. For an entire rank sweep, consecutive h multiply v by (1+x)^(-1) (a prefix XOR). If the increasing lower band edge removes c_0, then after that prefix XOR shift off the constant and subtract c_0 (1+x)^(-h) before shifting, where h is the new jump. Its coefficient at j is binom(h+j−1,j) mod two, which is one iff j and h−1 have no common set bit. Thus all consecutive updates can reuse the particular solution, with O(L+Q) work per endpoint and linear space.

## Prime anchor and already checked samples

Use n=32,768 gaps starting at prime 3, and lower edge A=ceil((n+h)/2)+1, so the later band is inside the paying half of [§10 of the Granville paper](https://arxiv.org/html/2612.17568v1#S10). The largest normalized gap through prime rank 65,536 (prime 821651) is 56. The old endpoint alone forces the following *exact* minima:
```
h          0      1      7     31    255   2047   8191   12287  16383  16384
min     8304   8186   8112   7906   7459   6291   5098    3811   4044   4112
```
These are much stronger than count division on the long high-popcount jumps; at h=16383 that simple division only gives one from the deepest-quarter count. No later ending bits enter the minima. Separately, literal normalized integer folding of this finite prime prefix verifies that its whole row 94 is binary (row 80 still has three values above one). That is a **different** finite certificate, allowing the magnitude-cap hypothesis in §10 when needed on these actual ranks. It is not true for arbitrary extensions just because their parity budgets hold; no fixed-depth cap is known on the infinite prime array.

The source prefix and decoder were also compared to direct enumeration on 1,524 finite affine targets (jump at most five, syndrome length at most seven). The all-order missing theorem lies on the prime side: show that this affine distance stays large on useful anchor ranges, at the same time as one proves a deep magnitude cap.

## Exact full sweep, not just transported samples

Sweeping all 32,769 jumps h=0,...,32,768 from the **one** measured antidiagonal gives these exact values. The smallest minimum over the former 16,385-rank interval is **3,435** at h=13,040; it guarantees more than the previous lower bound 129 without reading any later endings. There are **32,488** jumps with minimum at least 56, including every h=0,...,32,427. In absolute ranks this is a continuous certificate from **32,768 through 65,195**. The first parity-only miss is h=32,428, where the exact minimum is 55 but the actual later band can of course contain more. The last individual certified endpoint is rank 65,287. These limits are for what the one anchor alone forces; they are not failures of the actual prime array.

The separate row-94 cap applies on the entire tested actual prime prefix. Combining it with the budget on every certified rank gives the hypotheses of the upper/lower-half criterion in [§10](https://arxiv.org/html/2612.17568v1#S10) on those ranks, hence the complete antidiagonal and its exact next-gap interval there. Existing direct finite verification in that paper goes farther; the gain here is a robust analytic certification of the parity half for **every ending extension of one measured anchor**, and a separate shallow check for the height half.

[Exact standalone replay](https://github.com/eliottcassidy2000/math/commit/9744c67394bdb6c62c73678d4d58a0b3a69f5901).

**Close the finite interval with just a second anchor.** Measuring the parity antidiagonal at rank 49,152 as well, the exact minimum over all bits following that second anchor is at least 7,948 at **each** of the final 341 ranks 65,196 through 65,536 (minimum attained at rank 65,208). The two measured anchors therefore certify every paying-band budget from rank 32,768 through 65,536 inclusive, **32,769 ranks**, with the original 56 bound on normalized gaps. The shallow cap proof plus this parity proof gives completeness on the whole finite interval. The replay includes both the inverse-series check and the separate actual height sweep.
