# Gilbreath zero-driver collars: exact prime-ending kernel and a Shiu obstruction

This extends the [million-gap driver certificate](gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) and the [shared residue–height chart](erdos-gilbreath-anchored-tensor-ray-joint-residue-height-threshold.md). The finite certificate after the binary reset counts odd drivers to reduce an incoming height to at most one. A fixed depth bank cannot guarantee even one odd driver at all sufficiently late prime endpoints: there are arbitrarily late zero collars of every fixed width, and arbitrarily many consecutive endpoints sharing one. This follows unconditionally on genuine consecutive primes, not on a scaled synthetic array.

## Exact common-source kernel

Let p_i be consecutive odd primes, c_i=(p_i−1)/2 mod 2, and x_i=(p_(i+1)−p_i)/2 mod 2, so x_i=Δc_i over F₂. For endpoint j use the driver convention e_r(j)=Δ^r x_(j−1−r) from the million-gap note. It is the parity of the actual integer absolute-difference cell, independently of the comparison signs.

Fix R≥0, K≥1, and L≥1. Require every driver at depths R,…,R+K−1 to be zero for the L consecutive endpoints j₀,…,j₀+L−1, with j₀≥R+K. Then the following conditions are equivalent:

1. All LK named driver parities vanish.
2. A single consecutive block of K+L−1 entries of Δ^R x is zero, starting at j₀−R−K.
3. On the common raw block of R+K+L prime-ending bits starting at j₀−R−K,
```
c_i = sum_(d=0)^R alpha_d binom(i,d) mod 2,
```
where i is measured from the start of the block and the alpha_d are arbitrary bits.

For one endpoint write y=Δ^R x and enumerate the driver readings by s=0,…,K−1. The s-th reading is Δ^s y_(j−1−R−s). In reversed source order its newest index is j−1−R and its newly exposed index is j−1−R−s. The coefficient of the newly exposed value is 1. Thus the K measurements vanish iff the whole K-source interval vanishes. Consecutive endpoints give overlapping or touching intervals whose union is exactly the block in condition 2. Finally Δ^(R+1)c=0 is a recurrence with leading and trailing coefficient 1. The displayed Newton basis satisfies it by Pascal's identity and takes arbitrarily specifiable values on the first R+1 positions (the evaluation matrix is unit triangular). This proves condition 3. In particular the rank of the entire LK-row parity bank is precisely K+L−1, not LK, and there are exactly 2^(R+1) raw binary words that fit.

The recurrence extends uniquely to a two-sided tape. Its period divides the first power of two ≥R+1, since (1+Δ)^(2^m)=1+Δ^(2^m). The number of kernel tapes with period dividing 2^m is exactly 2^min(R+1,2^m): the period equation is Δ^(2^m)c=0, so it kills exactly the Newton coefficients of order ≥2^m if those are present. In particular the K=L=1 test is a local recurrence, while a long strip demands one *common periodic extension* throughout. For the dyadic R=K=B case, B a power of two, the same statement says c_(i+B)+c_i is constant on the common overlap. Both repeated and complemented prime-ending words are allowed; half-gap parity alone drops that constant.

## Genuine prime collars, even at several moduli

[Shiu's Strings of Congruent Primes](https://doi.org/10.1112/S0024610799007863) gives arbitrarily long blocks of consecutive primes in a prescribed reduced residue class. Apply it to class 1 mod 4. Every half-gap in such a block is even, so the constant c branch of the kernel is realized by genuine consecutive primes. Choose a block of at least R+K+L primes; then all LK driver reads vanish in unison. Arbitrarily late occurrences follow from arbitrarily long blocks (take a long block and its late subblock).

More generally fix any finite list of half-gap read moduli m_j ≥2, take Q=lcm(4,2m₁,…,2m_s), and use class 1 mod Q. All half-gaps in the raw block are multiples of lcm(m₁,…,m_s). All integer absolute-difference cells whose dependency cones lie in the block are also multiples of this number. Thus upgrading to several fixed congruence lanes does not rule out simultaneous zero reports, even if one uses the full common source rather than one local witness per modulus.

This does **not** show that the inherited reset fails, that the incoming height exceeds one on one of those endpoints, or that the wall fails. The finite method could still extend through a growing horizon or a second certificate bounding the incoming height on precisely these silent collars. It does show that proving a uniform positive parity count in a fixed window, by ruling out the zero pattern among actual primes, cannot supply that extension.
