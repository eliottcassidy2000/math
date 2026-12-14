# The contiguous Gilbreath cooling band is a full-rank terminal read

In the [Granville model proof, Section 10](https://arxiv.org/html/2612.17568v1#S10), one needs a cap of 1 in the deep half of the right antidiagonal and enough odd cells in that same contiguous band to pay for the largest input gap. On actual primes, the [fixed-prefix projection](https://github.com/eliottcassidy2000/math/commit/805806c339d18c54a33d02686bec478a217ed7dc) gives strong permanent lower bounds on *periodic phase bands*. The following exact theorem says why that evidence is not the missing contiguous-band step. It uses the [sparse Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sparse-pascal-audit-upper-sets.md) in a different direction: recover the named terminal inputs from consecutive shifted reads.

## Invert any contiguous band using the equally long terminal block

Write b_i=(p_i-1)/2 mod 2 for the odd-prime ending tape (the identity works for arbitrary odd increasing input sites). At an endpoint with n normalized gaps, put
     
    c_d = XOR_{j=0}^d binom(d,j) b_(n-j), for 0<=d<=n.

Normalized antidiagonal depth d−1 has parity c_d if d>=2; at depth 0 there is an additional fixed toggle from subtracting one in the gap normalization. Fix any contiguous band d=a,...,a+L−1 and freeze all input sites except the last L endings b_n,...,b_(n−L+1). These L unfixed bits affect the L readings through the matrix C_(i,j)=binom(a+i,j) mod 2 for 0<=i,j<L. Vandermonde gives
     
    C = P Q,
    P_(i,h)=binom(i,h), Q_(h,j)=binom(a,j−h),

with out-of-range coefficients zero. P is unit lower triangular, Q unit upper triangular. Thus every possible band parity word has **exactly one** terminal L-bit choice, independent of the frozen prefix. A parity-only certificate based on initial sites cannot force even one odd cell in any such band under arbitrary later increasing odd sites, no matter how many periodic-band lower bounds coexist. This is not a statement that actual primes can realize the terminal choices. It also persists under fixing any odd-modulus residue for each fresh odd site: CRT can choose either ending mod 4, then choose the lift large enough to keep sites in order.

For the entire terminal depth band d=a,...,n the all-zero target has an additional interpretation. It is exactly the completion obtained by extending the first a endings by the recurrence Delta^a b=0 over F_2, with Delta=1+shift. That recurrence is uniquely determined by its first a letters, and gives c_d=0 for every d>=a. Uniqueness follows from the matrix above. Its period divides the next dyadic power P>=a, since Delta^P=1+shift^P. In fact the measured contiguous deep parity vector is the reverse Pascal transform of the fresh *discrepancy from this anchored recurrence*, with the preceding contribution removed. This gives an exact reformulation of the needed prime-side check: bound the Hamming weight of the **transformed** newest-half discrepancy, and separately control the integer heights. A distance-to-periodic statistic on its own is not that transformed weight.

## Exact prime-side benchmark in Section 10 coordinates

Enumerated through 32,768 normalized gaps, ending at odd prime 386,119, with integer differences, not only parity. For each n, the depths r>=ceil(n/2) are the paper's paying band; its cap lemma includes one more cell r=ceil(n/2)−1.

* The cap of 1 holds on that larger band at **every** scanned endpoint.
* For every scanned n>=15, the number of odd cells in the paying band is at least the maximum normalized gap among the first n. The last deficit was n=14.
* At n=32,768 there are **8,304** odd cells in the paying band and the largest normalized gap seen is **55**. The lowest paying-band odd count divided by n over 1,024<=n<=32,768 is 318/1447, about 0.219765.

This finite benchmark checks two ingredients stronger than completeness alone. It is not an infinite lower bound or height cap. The replay also exhausts all terminal bit choices for small bands to test the exact rank assertion.
