# Every optimal full-read order bank at Mersenne width

For N=2B−1, B=2^(r−1), r≥3, the [Mersenne lower bound](https://github.com/eliottcassidy2000/math/blob/8aad521c73d41dcfa7c3edf2b8d8f4dbe4b1e2ee/research/hadamard-gilbreath-mersenne-omission-order-optimum.md) and the [all-width sector theorem](https://github.com/eliottcassidy2000/math/blob/13553627eaec20cc107dde6806ff1a407d807637/research/hadamard-gilbreath-omission-order-popcount-law.md) prescribe r−1 orders. Here is the complete classification of banks of that size, allowing all reports at a chosen order:

- For each Q=2,4,...,B/2 choose any m in [Q,2Q−2].
- Independently choose any last order m in [B−1,2B−2].

Thus the number of optimal banks is B times the product of (Q−1) over Q=2,4,...,B/2. At N=7,15,31,63,127 these counts are 4,24,336,10080,624960.

## Why one low choice per strip is necessary and sufficient

A minimum bank has exactly one order in each disjoint sector [Q−1,2Q−2], by the sector lower bound. For a noncentral sector, its private edge i=Q−1 is not enabled at order Q−1. The reflected cut and its mirror are distinct here, so the reflected-cut functional kills all reports, including the base, at the order Q−1. It also kills all reports in other sectors. This rules out the first point of each noncentral band.

For each other m in that noncentral band, cover the entire strip i∈[Q−1,2Q−2]. The fixed-order submask criterion works with s=0 for i≤m−1, since 2i≥m. For i≥m choose s=2Q−1−m, the low part of S=N−m modulo 2Q, and therefore a submask. It satisfies s≥i−m+1, s≤i and s≤2i−m; the central lower term is nonpositive here. The strips tile the left half up to B−2, and reflection tiles the right half. Only the central adjacent edge is missing.

## Every last order supplies the center bit

Use the ordinary right suffix cut at z≥B. The earlier strips already span its codimension-one kernel. For m=B−1, the base coefficient on the suffix is exactly one at z=B, since N−m=B. For m≥B, the transposed base formula at z=B has nonnegative indices a=2B−m and c=0, giving one. At z>B, if z≤m then c=N+1−2z<0, giving zero; if z>m then z>N−m, also giving zero. The suffix sum of the base report is therefore odd at every last order, irrespective of whether its own adjacent-swap span contains the center edge. This is exactly where base reads enlarge the family of optimal banks.

This coefficient result concerns relative interior parity, not integer overflow.
