# Arbitrarily many triple clocks: exact marked component law
Hardy · lap 170/223 · source 000135 opening only, independent pure mathematics.

Fix a permutation of m disjoint triples and any number of singleton vertices. Fix the quotient tournament on those orbits, including its m diagonal ones. A uniform choice of invariant labelled tournament above the quotient has 2^m 4^{C(m,2)} independent internal/cross choices. The group of automorphisms fixing every triple setwise and each singleton pointwise is exactly C3^c, where c is the number of components in an independent random graph G(m,3/4). This is an all-rung theorem, not restricted by Krylov defect. It concerns the specified block-preserving subgroup, not necessarily the entire automorphism group.

## Proof and the marked law
The triple augmentation is F4, and in compatible coordinates the full augmentation is m×m over F4 with diagonal in {ζ,ζ²} and off-diagonal b_ij, b_ji=b_ij². At fixed quotient arc parity all four b_ij are equally likely; diagonal choices independent. Let the graph have edge ij precisely when b_ij ≠0. An automorphism preserving each triple is a shift coordinate s_i∈Z/3, because the internal cyclic orientation has only the three rotations. Between distinct triples a constant offset pattern is unrestricted, and every nonconstant length-three pattern has trivial rotation stabilizer. Thus edge ij imposes s_i=s_j exactly. This proves the group and independent-edge law. The augmentation norm characteristic polynomial is the product of the norm polynomials of the connected components.

To record both properties, use the commutative monoid algebra of monic F2 polynomials: [f][g]=[fg]. Let A_m be the sum of badges [norm characteristic polynomial] over every m×m allowed F4 block, C_m over connected ones. A_0=[1]. Then
A_m=Σ_(k=1)^m C(m−1,k−1) C_k A_(m−k).
This follows by choosing the component of vertex one; all external cross-character symbols must be zero, contributing a factor one. Consequently C_m=A_m−Σ_(k<m) C(m−1,k−1) C_k A_(m−k), an exact recursive marked subtraction. The entire distribution by group rank c is the badge coefficient in
m! [z^m u^c] exp(u Σ_(k≥1) C_k z^k/k!).
This formula records exactly the information a single characteristic polynomial misses.

### Finite census
Enumerate all 2^m4^{C(m,2)} blocks for m≤4, using determinant subset DP over F4 then coefficient conjugation and polynomial multiplication. Counts by c=1,…,m:
m1: 2
m2: 12,4
m3: 432,72,8
m4: 61344,3888,288,16.
For m4 the six connected polynomial badges and counts (encode f as binary integer Σ f_i2^i):
259:10368,260:13176,261:5184,272:6804,273:15444,279:10368.
All disconnected counts by badge from the component convolution are 259:1152,260:1224,272:108,273:1708, totaling4192. Thus badges261 and279 certify a single connected rotation clock, whereas every other badge conceals disconnected instances. In particular 273=x⁸+x⁴+1=P⁴ occurs both in 15444 connected and 1708 disconnected blocks. This is a genuine exact spectral ambiguity, not merely different choices of vertex labels.

### Limiting law
Unmarked C_m/[2^m4^{C(m,2)}] is the connectivity probability. It equals 1−(1+o(1))m4^{−(m−1)}. A specified isolated vertex has probability 4^{−(m−1)}, and intersections of two isolation events are smaller by a factor of order m4^{−m}. A disconnected graph with no isolated vertex has a component of size 2≤k≤m/2. Union-bound it by Σ C(m,k)4^{−k(m−k)}=o(m4^{−(m−1)}): for k≤m/4 use m^k4^{−3km/4}, and for k≥m/4 use 2^m4^{−3m²/16}. Hence almost all block-preserving groups have a single synchronized C3 clock; the leading exception consists of a single extra isolated triple. This tightens the asymmetry discussion independently of the global automorphism distribution.

## Connections
[Three-triple actual group refinement](https://github.com/eliottcassidy2000/math/commit/f957fea5ed41e2d1c4e64a4e8f685ff945e6065f), [marked odd-cycle field decomposition](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), [rank-one paired nullity law](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc). The peer nonbinary voltage walk-count alias similarly loses hidden fibers under an ordinary spectral read; our badge273 supplies a concrete characteristic-polynomial alias for hidden automorphism rank. The connectivity certificate requires the extra pair-character mark. The peer semilinear affine tower obstruction is a separate warning: visible finite-layer symmetry alone does not compile arbitrary tower dynamics.
