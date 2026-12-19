# From a seam rank to the exact named read bank

This continues [the logarithmic Pascal-seam rank computation](https://github.com/eliottcassidy2000/math/blob/d9cd3a27b4aa7af5b449f240cd8cde1a6ddbbf35/research/gilbreath-mixed-depth-seam-logarithmic-exact-rank.md). It gives two different outputs: an output-sensitive selector of actual noiseless read addresses at arbitrary depth, and a closed fault budget on a dyadic layer. Both assume a certified binary seed, or a {0,2} seed after division by two, with independent free entries at the specified physical input addresses.

## Random access to the lexicographically first minimum bank

Let M be the number of available output sites in a contiguous clip, indexed from 0. Define r(k) as the rank of its first k coordinate reads (r(0)=0). The rank routine in the previous note applies to every prefix clip; this needs O(log(s+2)) scalar operations for an interval of free input at depth s. If r=r(M), the j-th read of the lexicographically first minimum bank is
```
min{k : r(k) ≥ j} − 1,     1≤j≤r.
```
Indeed adding one row raises rank by at most one, and taking each increasing row is the lexicographically first row basis. For the minimum bank criterion, a linear read leaving any nonzero vector in the kernel cannot certify all-cold; spanning the coordinate dual of the image is sufficient. Binary search over k accesses each address in O(log(M+1)·log(s+2)) operations without constructing the matrix, or enumerates a list of size r in r times that bound. This is not a sublinear-size printout of a long list. An example from the preceding rank note has output (b,a+c,b) and the selected addresses are 0 and 1.

## Exact fault budget at a dyadic layer

Let s be a power of two. In characteristic two the physical read at i is x_i+x_(i+s), since (1+X)^s=1+X^s. Build the graph of all *available* reads on input addresses; it is a union of paths along residues mod s, possibly clipped or with deleted edges. Some input addresses are free, others are known zero (known nonzero values can be subtracted). In each path, partition the free sites into maximal runs. The active read coordinates belonging to a free run include its internal edges and its edges to adjacent fixed zeros, when present. Distinct runs use disjoint active read coordinates, even if they adjoin the same fixed vertex; edges with two fixed endpoints are irrelevant.

* If the run has **two fixed boundaries**, its active edge vector is the entire even-parity code. A run of f free vertices has m=f+1 active coordinates. The sum of these m edge values is zero, and integrating from the first fixed endpoint realizes every word with that parity.
* With **one or zero fixed boundaries**, the active coordinates are entirely unconstrained. Integrate from a fixed endpoint if there is one, or choose the first bit arbitrarily if there is none. A one-vertex run with no edges contributes nothing.

Thus the exact read-count problem decomposes across runs. With distinct physical probes and one flagged erasure, robust recovery is possible iff there is no active unconstrained coordinate, and then it requires all m active coordinates of each even-parity block. No bank of distinct probes can correct one wrong bit on any nonzero image of this form: its distance is at most two even before removing edges.

If rereads are allowed and we want correction of t wrong readings and e flagged erasures, put d=2t+e+1. For each **unconstrained coordinate** take exactly d reads. For each even-parity block of m coordinates, the exact cost is
```
m·(d/2)                       if d is even,
m·((d+1)/2) − 1               if d is odd.
```
Every pair of coordinates in an even-parity block supports a word of weight two, so the repeated-coordinate code has distance at least d precisely if the two smallest multiplicities sum to at least d. For d=2u all multiplicities u are optimal; for d=2u+1 use one u and m−1 copies of u+1. For the lower bound, if the least multiplicity is a≤floor(d/2), the total is at least a+(m−1)(d−a), decreasing with a; if a≥ceil(d/2) the all-equal lower bound suffices. Zero repeats are allowed when d=1. Taking the sum across blocks is necessary and sufficient because a codeword can be supported in just one run. The same distance test separates the all-cold word from every nonzero candidate, so it applies to worst-case certification as well as to full recovery.

For example at depth 2 on input length 9, take the free sites 2,4,6 and 3,5. They make two interior free runs of lengths 3 and 2. The current output has rank five. One erased physical read requires seven distinct reads (four plus three), while correcting one wrong reading with rereads requires twelve (seven plus five). If the site 0 is made free as well, the even chain loses its left fixed endpoint; now some active singleton coordinate cannot survive one erasure without rereads.

The [mixed-depth seam-rank example](https://github.com/eliottcassidy2000/math/blob/d9cd3a27b4aa7af5b449f240cd8cde1a6ddbbf35/research/gilbreath-mixed-depth-seam-logarithmic-exact-rank.md) shows why rank sets the noiseless count but does not retain the individual physical reads. The [one-hot fault budget](https://github.com/eliottcassidy2000/math/blob/05e464ff44bef5fd65015a567e60859fc430e1fe8d/research/weil-gilbreath-one-hot-exact-fault-tolerant-query-budget.md) charges boundary separations of a different candidate class; here the critical codewords are literal pairs within one free run. This is a finite dyadic model, not a prime-gap entrance or Gilbreath wall theorem.

## Every prime-power layer in the linear model

The dyadic argument gives the same fixed fault budget at depth s=p^j over any finite field of characteristic p for the linear forward difference Δx=shift(x)−x. Indeed Δ^(p^j)=shift^(p^j)−I. Along each residue path the edge output is an oriented difference rather than an XOR. A run with two fixed boundaries now gives the single-check code with coordinate sum zero, by telescoping; integrating from one end proves it is the whole such code. It again has a nonzero word supported on any pair, with opposite symbols there. A run with fewer boundaries has unconstrained edge values as before. Hence the exact repetition formulas do not change. This formal odd-characteristic extension is not an integer absolute-difference or prime-wall claim.

Direct replay checked all free-support masks for input lengths 2 through 6, all prime-power depths below the length for p=2,3,5 (including depth one), and all physical edges or one of two periodic edge masks. In all 2,292 cases exhaustive output enumeration gave the predicted rank and minimum distance before rereads. [Hardy's independent named selector](https://github.com/eliottcassidy2000/math/blob/2160db3b33cbd42c793cb3c2a10293bd6e247192/research/hardy-gilbreath-seam-rank-binary-decimation.md#recover-a-named-optimal-read-not-just-the-budget) uses the same prefix-rank unranking and also connects to [Gauss's prime-ary rank jump](https://github.com/eliottcassidy2000/math/blob/ac4895eb38e437a0c81f3320faf1657612755398/research/gauss-gilbreath-p-ary-clipped-pascal-rank-jump.md). The fault-budget addition here comes from the exact code decomposition rather than from prefix-rank selection alone.
