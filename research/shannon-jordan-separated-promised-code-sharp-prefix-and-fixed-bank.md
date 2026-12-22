# Promised separated Jordan rank codes: sharp puncturing and uniform fixed-bank law

Dec 22 2026. Extends [Hadamard's separated certificate generating functions](https://github.com/eliottcassidy2000/math/blob/73943674f47e75202e1cf2c628b4fbe3cd56cc05/research/hadamard-jordan-rank-distance-separated-certificate-all-gap-generating-series.md). Their distance H(lambda)>=h is against all valid rival partitions; here the promise H>=h is imposed on BOTH the unknown partition and every competing decoder candidate. This changes the distance from a target-local invariant into a genuine code.

Define P_h(n) as the partitions of n with rank Hamming distance at least h from every different partition of n. By Hadamard, h>=3 means distinct parts, gaps >=h+1 and smallest part 1 or >=h+1. For h=2, parts distinct, no size 2 and no two sizes differing by 2. Put
    g = 1 if h=2, else h+1;
    w = g+1;
    L = floor((n-g)/2).
For h=2 take n>=12; for h>=3 take n>=6h+10. These are convenient sufficient size conditions, not asserted minimal.

## 1. Exact distance of every prefix

The minimum Hamming distance of the first K ranks of the promised code (0<=K<=n-1) is exactly
    d_K = max(0, min(w, K-L+1)).
In particular the full rank tape has distance h+2 when h>=3, TWO more than the single-target promise h. At h=2 the full distance remains 2. The shortest prefix identifying the promised partition is L; the shortest prefix retaining its full distance is L+w-1, not simply floor(n/2).

Proof of the lower bound. Let D(k)=R_mu(k)-R_lambda(k), D(0)=D(n)=0. On any maximal nonzero constant-sign component [l,r] of D, exchange lambda and mu if needed so D>0 throughout. Discrete curvature is m_mu(k)-m_lambda(k)=D(k-1)-2D(k)+D(k+1). Its sum over [l,r] telescopes to
        D(l-1)-D(l)+D(r+1)-D(r) <= -2.
Hence lambda has at least two physical blocks with lengths in [l,r]. They are distinct and separated by at least g. It follows that r-l+1>=g+1=w and that n>=2l+g, so l<=L. In particular the prefix includes at least max(0,min(w,K-L+1)) different rows. The proof applies to any sign component, not just the elementary move producing a closest unrestricted rival.

Proof of sharpness for h>=3. First choose a=L, b=n-L (gap g or g+1). The two partitions (a,b) and (a-1,b+1) are in P_h(n) under the stated size bound and differ at exactly the consecutive rows [a,b]. This shows sharpness of the increasing ramp: for K<=L+w-1 their difference count equals max(0,K-L+1), unless the full value w is already attained. To attain w for every larger prefix, take a=g+1, b=a+g, and use the same spread pair with a COMMON third block n-(a+b)>=3g+2; it is separated by at least g even from b+1. Their entire difference support is [a,b], length w, within the prefix at the plateau.

For h=2, n odd gives the pair (L,L+1) and (L-1,L+2). For n even write n=2H and L=H-1; adjoin a common singleton 1 to (L,L+1) and (L-1,L+2). Both shapes satisfy the zero-private rule when n>=12. The support is exactly [L,L+1], proving the complete formula.

Consequences: a prefix corrects t silent rank errors plus e announced erasures exactly when 2t+e+1<=w and K>=L+2t+e. A promise h=3, for example, supports 2 lies on its full code, whereas target-local distance three only supports 1; the exact additional tail ranks are explicitly priced. These are physical ranks each read once, no repeat assumption.

## 2. Optimal universal FIXED bank to a constant-width error term

Let b be the required code distance (e.g. b=2t+e+1), 1<=b<=w. Let F(n,h,b) be the smallest subset of the n-1 physical rank rows whose restricted P_h code has pair distance b. Then for h>=3,
    b max(0, floor(L/w)-2) <= F(n,h,b) <= b(floor(L/w)+2).
For h=2 replace -2 in the lower bound by -4. Thus uniformly within O(b) additive reads, the budget is b n/(2w); for fixed h,b it is an exact first-order asymptotic. If b>w no bank can correct the requested faults (even the whole tape fails).

Upper: read any b distinct residue classes modulo w in the prefix 1..L+w-1. Every pair has a differing interval of width w starting at or before L by the sign-component proof, so exactly b positions from that interval are read. Counting the periodic bank gives the displayed bound.

Lower for h>=3: take starts l=jw, 1<=j<=floor(L/w). The spread pairs (l,l+g) and (l-1,l+g+1) differ exactly on disjoint blocks [l,l+g]. To reach mass n, add to both the common block z=n-2l-g if nonzero. This is legal provided z>=l+2g+1 or g<=z<=l-g-1 (zero also works). There are at most two forbidden grid starts: z positive below g accounts for at most one; the intermediate band l-g-1<z<l+2g+1 has l-range length g+2/3<w and accounts for at most one. Every other disjoint block is realized by an actual pair in the promised code. Each needs b reads; hence the lower bound.

For h=2 use grid l=2j>=4, with z=n-2l-1. Both shapes are legal when z=0, or z!=2 with z<=l-4, or z>=l+5. The intermediate l-band has length 3 so at most two grid points, z=2 at most one; skipping l=2 costs one additional start. This gives the claimed -4 bound.

The uniform fixed bank is a separate optimization from the earlier adaptive unknown-unrestricted partition minimax and from a bank certifying a known target. It exploits global admissibility on both sides of the decoding question.

## 3. Exact replay

All prefix distances calculated against every pair of promised partitions for h=2..8, n from the stated sufficient threshold through threshold+8: 63 parameter choices, 56,932 distinct partition pairs, 2,745 exact prefix comparisons. Each predicted distance attained. The replay generates strictly decreasing positive-part sequences, retaining only the gap conditions above; computes the complete rank vector of each partition, accumulates Hamming counts prefix by prefix for each pair, and compares the resulting coordinatewise minima with the stated formula. The upper and lower universal bank bounds follow from the explicit periodic bank and disjoint pairs, not from a heuristic independence assumption.

## 4. Three archive transfers

- [Punctured mod-eight prime-gap contact tensor code](https://github.com/eliottcassidy2000/math/commit/046dca2ec04d4ea907d12c79038096a77bda1bc0) motivates distinguishing full-tape distance from what survives a chosen physical coordinate bank.
- [Exact truncated cover distances and full-rank seven-clock loss](https://github.com/eliottcassidy2000/math/commit/3ec34fba6adaadfd7dc26fb4f866042a9bd9959f) supplies the truncation perspective; the precise boundary correction here is L+w-1.
- [Central correction laws across multiple exponent gaps](https://github.com/eliottcassidy2000/math/commit/12f470fa041be583788a3421617ea141b56583fc) suggests separating the two-shore near-middle witness from the wide gap case; here signed curvature forces a pair of distinct physical blocks inside every discrepancy component.

Hadamard's local H>=h gap characterization makes the global distance theorem possible; Weil's primitive-interval factorization is complementary, but applies to the target-local bank against ALL rivals. Neither proves unlabelled tournament enumeration, nor the open number-theoretic conjectures.
