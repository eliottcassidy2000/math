# Untwisted wave: exact scalar distance for every bank of four or more full-period probes

Extend [Euler's distance-three result](https://github.com/eliottcassidy2000/math/blob/5ea16397ff3eaa656e5f4a223bef657d2bac1946/research/euler-untwisted-wave-three-bit-obstruction.md) and [Gauss's distance-two result](https://github.com/eliottcassidy2000/math/blob/c7f71bcacc3b7fd9099e91a5cd5ca2cfb1d2c27a/research/gauss-wave-all-banks-one-bit-and-many-whole-erasures.md).

**Theorem.** On an even ring of width N, let B be any injective bank of m>=4 distinct sites, each observed for one full N-tick period. The scalar Hamming distance of the output code is exactly m, except when B contains a full coset of a subgroup of Z/N of size m-1. In that case it is exactly m-1. In particular the exceptional case requires m-1 | N. Noninjective banks have distance zero. This closes all scalar-error/erasure thresholds at once, via 2e+r<distance.

## The common zero register

Use R=F2[z]/(z^N-1). Translate one zero site to 0; then the trace at j is F_j v, where F_j=z^(1-j)Q_j and Q_j=1+z²+...+z^(2j-2). This is the earlier adjacent-trace parametrization. Let Z be the entire set of zero probes; assume |Z|>=2 and put g=gcd(N, all differences of sites in Z). Then the common kernel is exactly I=ann_R(Q_g). Indeed over F2[z], gcd(Q_a,Q_b)=Q_gcd(a,b) by the polynomial gcd identity for z^(2a)-1 and z^(2b)-1, dividing the common factor z²-1. Include Q_N, which is zero in R because N is even. Bezout proves both containments. Multiplication by F_j preserves I, so every active trace belongs to I.

If Q_g y=0, multiplication by 1+z² forces z^(2g)y=y. Let L=N/g. If L is odd, the orbit size of translation by 2g is L; a nonzero trace has weight at least L. The repeated pattern of period g consisting of one 1 per block attains it: g is even, and the g terms of Q_g hit each residue of the relevant parity twice. If L is even, the period is 2g, and Q_g sums all g entries in each parity class of the period, so each parity must have even weight. A nonzero pattern therefore contains at least two ones in a 2g-block, and the total weight is at least 2(N/2g)=L. This is attained for g>=2 by two ones of the same parity in that block. When g=1 the kernel is zero, impossible for nonzero input with a zero probe. Thus in all feasible cases the exact minimum nonzero weight in I is N/g.

The zero sites belong to one residue class mod g, so |Z|<=L. With a=m-|Z| nonzero traces, each has weight at least L and hence total weight >=aL>=a|Z|>=m-1. For |Z|>=2 equality requires a=1 and |Z|=L; that is, the zero sites form the full coset of the subgroup of order m-1.

If there is exactly one zero trace, weight m-1 would require m-1 singleton active traces. Each F_j v would be a unit, and all F_j would be monomial translates of each other. But their support sizes min(j,N-j) coincide at at most two distinct nonzero sites, impossible for m>=4. If there are no zero traces, weight >=m immediately.

## Sharpness

There is always a nonzero traveling singleton wave with trace z^j at site j (it satisfies the spatial recurrence), so distance <=m. If a full zero coset has size L=m-1, its common kernel I is as above, nonzero because injectivity with a single extra site forces that site to lie outside the coset, hence g>=2. The final site's F_j is injective on I by bank injectivity, hence surjective because I is finite and preserved by F_j. It therefore hits a minimum-weight trace of weight L. This realizes distance m-1.

The result for m=3 is exactly Gauss's two additional obstructions (antipodal or unit-centered triple), and m=4 recovers Euler's equispaced triple obstruction. Full-period scalar distance is not whole-probe distance.

## Exact finite replay

Enumerated every nonzero adjacent trace pair and every bank of m>=4 at N=4,6,8. Using T_(j+1)=(z+z^-1)T_j+T_(j-1), the distance histograms were respectively {4:1}, {3:6,4:9,5:6,6:1}, and {0:2,4:76,5:48,6:28,7:8,8:1}. All injective banks agreed with the theorem.

Three archive bridges:
- [Square-torus shear](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-torus-shear-spectral-recovery-late-walks.md): gcd periods dictate packet support, not just low return moments.
- [Petersen weighted port](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md): readout weakness depends on the exact named zero shore, not merely its size.
- [Precision simplex frieze gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md): all individual zero tests merge into one gcd precision kernel, but its two parity components still impose an independent constraint. This is explicit finite binary transport, not a proof of Gilbreath or a general arithmetic gluing conjecture.
