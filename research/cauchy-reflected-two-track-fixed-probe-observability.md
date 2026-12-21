# Fixed-site observability of the reflected two-track clock

For the [two-track reversible Selfridge clock](https://github.com/eliottcassidy2000/math/blob/d3a5962756a2c069bdb3010e214a0679c7c32c0e/research/cauchy-sierpinski-reflection-symmetric-two-track-cover-clock.md), observe only the current track at marked sites for a full period of N ticks, N even. A single site always leaves N free bits. Two sites recover every initial state **iff their separation is coprime to N**. More generally, a set of sites works iff all its differences jointly generate Z/N. In particular, on the width-36 ring spacing 1 recovers all 72 bits in 36 ticks, spacing 6 leaves 10 hidden bits, and spacing 18 leaves 34. These are arbitrary-state tests, not necessary budgets for choosing among a specified finite list of covers or omission patterns.

## Exact hidden dimension

After translating one probe to 0, let d=gcd(N, all offsets); take d=N if there is only one probe. Write N=Hh and d=Ee with H,E powers of two and h,e odd. The hidden dimension is

    (e−1) min(H,2E) + min(H,2E−2).

For proof put z equal to the cyclic time shift and work in A=F₂[z]/(z^N+1). A zero trace at site 0 leaves an arbitrary time word w at site 1. The wave equation is u(j+1)=(z+z⁻¹)u(j)+u(j−1). It has the unique spatial extension

    u(j) = [z^(j−1)+z^(j−3)+...+z^(1−j)] w     (j≥1).

It closes around the spatial ring for every w: at j=N the sum vanishes, and at j=N+1 it equals 1, since the consecutive step-two exponents visit each accessible time position twice in a block of length N. Every such doubly periodic solution is exactly the orbit of its t=0 row and preceding row. This also gives an explicit parametrization of the hidden states at one site. A second zero trace at offset a requires that ((z^(2a)+1)/(z²+1))w=0 up to a unit. For multiple probes intersect these annihilators. At any odd-order root ζ≠1 surviving all offsets, the order divides their gcd with h and the common multiplicity is the minimum of H and twice the smallest power of two in the offsets. At ζ=1 subtract 2 before taking the minimum with H. Since e|h, there are e−1 nontrivial common roots. Including N itself as the harmless offset for the gcd gives the displayed formula, including the singleton case. The rank benchmark follows: two bits per tick require at least N ticks to reconstruct the 2N-bit state. Good two-probe placements attain it.

For comparison with a twisted one-site reader: the single-probe rank here is exactly N, while the initial state has dimension 2N. Reflection plus the missing track cannot be ignored. For example, the spatial reflection-fixed state space has dimension N+2 when N is even, so one current-track probe still cannot recover every reflection-fixed state. This differs from the [twisted seam and conjugated-reflection model](https://github.com/eliottcassidy2000/abstract-structures/blob/3f6acfd4272a39eb29967ad17e9020059e65d194/abstract-concepts/sierpinski-reversible-seams-thickening-and-independent-colors.md#one-site-readout-and-twisted-reflection), which reads a full color symbol.

## Additional placement consequence

If N has at most two distinct prime factors, any successful bank contains a successful pair. For two primes, any set without a successful pair maps to a clique in the two-coordinate rook graph: each pair agrees in at least one coordinate. Any such clique has one coordinate constant, so the entire bank fails. Conversely for N=30 the sites 0,2,27 recover collectively though no pair works (the three separations share primes 2,3,5 respectively with N). For any irredundant successful bank with at least three sites, each essential site has its own witness prime modulo which the remaining sites all agree. A witness cannot serve two sites, because there is a third one. Conversely use CRT to choose one site dissenting at each distinct prime, provided there are at least three. Thus the largest irredundant bank size is max(2, number of distinct prime factors of N).

## Crosswalk and limits

- [June LRC14 observability scout](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/05-knowledge/hypotheses/HYP-3300-lrc14-observability-morse-proof-angles.md): a finite sidecar observability matrix becomes an exact annihilator here. This does not solve LRC14.
- [Joint affine readout for Erdős #25](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/05-knowledge/results/erdos25_joint_affine_readout_boundary_20261210.md): preserve the shared clock, not independent marginals. The irredundant three-probe example is a finite instance where joint tests do strictly more than every pair.
- [Torus straight seam and inverse-Gram price](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/05-knowledge/results/ramanujan_torus_straight_seam_inverse_gram_price_20261212.md): geometry can distinguish seams of identical local type. Here a nearest-neighbor seam is optimal but so is every unit spacing, showing a genuine difference from the inverse-Gram objective.

The reconstruction gives access to all retained quantities; it does not replace a guard-count certificate. In particular parity, singles minus pairs, and full witness count are different observations. The square of the transfer here describes multiplicities in characteristic two, not the permutation holonomy square on Moore graphs. Direct binary Gaussian elimination checked all 900 spacings over even widths up through 60.
