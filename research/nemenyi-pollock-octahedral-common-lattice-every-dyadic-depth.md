# Global seven-term witnesses at every common-lattice dyadic depth

In the reserved-triple chart for 5m³, keep m−1,m,m+1 and four more positive distinct indices of mean m. The [dyadic valuation identity](https://github.com/eliottcassidy2000/math/blob/77be5c79f220c637fa2f306492197f2c3707a36c/research/nemenyi-pollock-octahedral-fixed-ratio-sieve-and-dyadic-freeze.md) is v₂(ABC)=v₂(m)−1. On the common FCC/BCC grid A,B,C are all even, so depth v₂(m)≥4 is necessary. It is also **globally attained at every depth s≥4, infinitely often at each depth**, with seven distinct positive octahedral indices. This is an existence theorem at each depth, not a claim for every root at that depth.

## Four seeds and a sheet-preserving Pell continuation

For the four lower depths use these exact packets (the three reserved indices are implicit):

| v₂(m) | m | (A,B,C) | four companion indices |
|---:|---:|---|---|
|4|1360|(306,210,390)|1813,1213,1117,1297|
|5|160|(20,2,62)|202,138,120,180|
|6|448|(86,68,140)|595,387,369,441|
|7|896|(116,56,−346)|809,1099,1039,637|

The depth-five seed also appears in the [common-lattice orbit at 160](https://github.com/eliottcassidy2000/math/blob/2de81cb7c742b4be32589573d668992f0768fab3/research/heraclitus-pollock-octahedral-common-lattice-integer-pell.md). Write m=bk, C=ak (ratio in lowest terms), L=A+B, R=A−B. The exact cubic equation becomes

    H k²−J L² = N,
    H=2b(b²−6a²), J=3(2b+a), N=3(2b−a)R²+38b.

Freeze R. The four seeds give (a,b)=(39,136),(31,80),(5,16),(−173,448), with H,J positive and HJ respectively 2377881120, 58125120, 376512, 41064549120, all nonsquare. For any positive unit α²−HJβ²=1 with β>0, iterate the matrix with rows (α,Jβ),(Hβ,α). Its determinant is 1, so some positive power is the identity modulo 2^(s+1). Use that power to preserve v₂(m)=s and preserve L,R≡each other mod 4, hence even A,B and even C. The positive branch has k→∞ and L/k→λ=√(H/J). For these four ratios λ+|a|<2b and λ≠|a|,2|a| (directly compare squares with H/J). The four leading indices, divided by k, are b+(a+λ)/2, b−a/2, b−a/2, b+(a−λ)/2. They are positive, distinct from b, and distinct from one another except for the middle pair, whose actual difference is the fixed nonzero R. Thus all sufficiently large iterates are positive and distinct, including from the reserved three. Each seed itself also has that property.

## One common-lattice orbit covers all remaining depths

Use the [ratio-1/24 seed](https://github.com/eliottcassidy2000/math/commit/c0106cb9b475d0fe425a9a7cecd54845c53816be) in coordinates m=48K, (A,B,C)=(2(U+190),2(U−190),2K). Then 2280K²−49U²=47·190²+19, with (K,U)=(80,513). The fourth power of 191+4√2280 induces the following integral step on (K,U):

    M = [[10646615041, 1560781712], [72624128640, 10646615041]].

This preserves even K and odd U. The seven indices are 49K±2U, 47K±380, and 48K−1,48K,48K+1. At the seed they are positive and distinct; as K increases, U/K tends to √2280/7∈(6,7), so they are again positive and distinct for every sufficiently large iteration. All three companion coordinates remain even.

Modulo 32 the step satisfies M≡I+16E, where E has just the upper-right 1. Binomial squaring gives M^(2^t)≡I+2^(t+4)E mod 2^(t+5) for all t≥0. In particular K_j is always divisible by 16 and U_j is odd. Adding 2^t to j changes K_j/16 by 2^t modulo 2^(t+1). Inductively, j mod 2^t → K_j/16 mod 2^t is a bijection. Therefore the exact depth s=v₂(m) takes every value s≥8 infinitely often; depth s has frequency 2^(7−s) along this common-lattice orbit. A high depth is an actual integer representation here, not just an available local lift on the mixed-parity orbit.

The octahedral index sum obstruction and the fixed-ratio sieve still apply. This closes the existence spectrum by depth in the common lattice, but does not cover a positive density of all roots or prove seven-octahedral Pollock.
