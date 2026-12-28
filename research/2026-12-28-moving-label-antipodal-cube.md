# Moving labels on the converse-equivariant tournament cube: exact index tariff

## Setup and result

Use the two cyclic sentinels A,B, transitive marker bank of k sites, m=n-6-k free sites, and fixed incidences A→B, A→F→B→M→A. Each free site has a distinct k-bit contact code. This is the paired-sentinel construction in [Transfer 792](https://github.com/eliottcassidy2000/each-problem/commit/235e880454ffd082401e691901a7d02abaccc5ee), except that the code bank need only be invariant under J(c)=1-reverse(c), not pointwise fixed.

Let f codes be fixed by J and p pairs exchanged, so m=f+2p. Let Q be the free-edge D=c(m,2) cube with the induced involution T=-Λ²P, where P permutes the free sites by J and the oriented edge variables are skew coordinates. The fixed-point-free portion of Q, and separately of its boundary, have **index, coindex and Stiefel–Whitney height exactly**
[
d-1,qquad d=\binom m2-p(m-p).
]
This is the exact price of moving labels: one loses p(m-p) antipodal directions. It is not a global upper bound for all equivariant tournament embeddings.

Proof. The sentinels are the only directed triangle modules among the vertices of the face: an overlapping module cannot properly cut a strong triangle; a triangle in the free bank is distinguished by the distinct marker codes; a mixed marker/free triple is separated by A. Hence an ordinary isomorphism fixes the two sentinels as blocks, fixes each transitive marker and every uniquely coded free site. The entire PL face injects into the label quotient by the same subface-to-vertex argument as Transfer 792 (a relabeling between interior points carries their minimal subfaces and thus some vertices). Converse plus the sentinel interchange and marker reversal acts exactly by T on the face. This preserves strong tournaments and the full cubical geometry.

The trace of Λ²P is c(f,2)-p: the fixed unordered edges between fixed sites contribute +1, and the p interchanged endpoint pairs contribute -1. Other edges occur in two-cycles. The minus eigenspace E_- of T therefore has dimension (D+c(f,2)-p)/2=D-p(m-p). Projection x↦(x-Tx)/2 is nonzero precisely off the fixed locus; normalization gives an equivariant map to S(E_-). Conversely each Euclidean unit vector in E_- can be radially rescaled by its maximum coordinate to the boundary of Q, equivariantly. Together these maps give equality of index, coindex and height by monotonicity. For the fixed-point-free full face, the same boundary sphere is available. This does not assert the same lower bound on every low-dimensional cubical skeleton: a paired-coordinate direction can consume two edge coordinates.

## Optimizing the transitive marker bank

For even k, J has exactly 2^(k/2) fixed codes and (2^k-2^(k/2))/2 two-cycles. For odd k there are no fixed codes. Thus feasibility requires m≤2^k and f≡m mod 2 with 0≤f≤min(m,2^(k/2)) for even k (also m-f≤2^k-2^(k/2)); for odd k, m even and f=0. Maximizing d for a feasible k means maximizing f. All these conditions are sufficient by selecting fixed codes and whole paired orbits. In particular the maximum feasible f is the largest integer ≤min(m,2^(k/2)) of parity m, for even k, provided there is sufficient paired capacity.

Let k0 be the least even feasible k with all m0=n-6-k0 free sites fixed, i.e. m0≤2^(k0/2). For sufficiently large n, the optimum over this family is either k0 or k0-2. Indeed k>k0 only decreases D. Odd k costs m²/4, and even k≤k0-4 has f≤2^(k0/2-2)<(m0+2)/2≤m/2, so p>m/4 and loss >3m²/16. All marker savings cost at most k0*n=O(n log n), while m=n-O(log n). For k=k0-2 put m=m0+2 and choose smallest p=ceil((m-2^(k/2))/2), which is positive by minimality of k0. The gain compared with k0 is
[
2m-3-p(m-p).
]
For p=1 this is m-2, for p=2 it is 1, and for p≥3 it is negative whenever m is sufficiently large. Hence moving labels can strictly improve the bound, but asymptotically **only in four consecutive orders immediately beyond a fixed-code capacity**: with even k=2a and n=6+2a+2^a+j, j=1,2,3,4, use p=ceil(j/2). The first two orders gain m-2 directions; the next two gain one. Elsewhere the fully fixed bank wins. This proves the leading loss n log n cannot be removed within this entire invariant-code family merely by exchanging free sites.

For example k=12, capacity 64, n=83 gives m=65,p=1,d=2016 (D=2080 minus64) vs k0=14,m0=63,D0=1953: gain63. n=85 gives m=67,p=2,d=2081 (2211 minus130), versus D0=2080. The exact formula rather than a dimension guess is important.

## Verification and connections

Independent enumeration of all k choices for orders 10 through 100000 verifies the optimizer formula and captures small-order deviations (e.g. n=15 and 17 can favor odd k). The trace identity follows also by counting signed fixed pair orbits and ordinary two-cycles. The method extends the distinction between literal relabeling vs scalar orbit count in [two-reverser pair-orbit incidence](https://github.com/eliottcassidy2000/abstract-structures/commit/f72b07dc4916877d07c7dd02529a0c3ac4997e15) and earlier [single-sentinel ordinary quotient](https://github.com/eliottcassidy2000/each-problem/commit/14b354c1b5ca8778861bfc9079a24508f66d911e). The general non-coordinate embedding question, and the indices of arbitrary partial-face skeletons, remain open. A moving free label is not a free antipodal coordinate.
