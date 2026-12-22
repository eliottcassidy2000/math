# Erdős #25: spectral divisor-cover gate for arbitrary simultaneous prime-power towers at bounded packet alphabet

This solves the multi-tower comparison left open in [Cauchy's divisor-face second-moment note](https://github.com/eliottcassidy2000/math/blob/b20b5d4d9c440b91520ecf8c15b9a755ff0deec7/research/cauchy-erdos25-bounded-breadth-dual-cover-one-prime-tower.md) in the important regime of a fixed bounded-size **packet-level prime alphabet**, with arbitrary exponents on all primes and distinct moduli. It does not assert the same bound for arbitrary row-dependent alphabets without a block-read condition. No unrestricted #25 proof.

## Spectral certificate for any finite packet

Let F_i be congruence cylinders of modulus b_i, beta their Haar union mass, lambda the fractional divisor-cylinder cover cost. By LP duality take nonnegative x_i with sum lambda and sum over rows inside any cylinder of modulus d <=1/d. In particular b_i x_i<=1. Define the normalized Gram matrix

    G_ij = gcd(b_i,b_j)/sqrt(b_i b_j) if the two residues are compatible, else 0.

Indeed G_ij is the inner product of sqrt(b_i) 1[F_i] and sqrt(b_j) 1[F_j]. For Z=sum b_i x_i 1[F_i] and v_i=sqrt(b_i)x_i, one has E Z=lambda, E Z²=v^T G v, and ||v||²<=lambda. Cauchy–Schwarz on the union gives

    beta <= lambda <= ||G||_op beta.

This works with arbitrary overlap, arbitrary exponents and even repeated moduli. The upper factor is the actual joint Gram norm, not a bare maximum pairwise correlation.

## Fixed alphabet theorem (all powers arbitrary)

Suppose each b_i supported on the same prime alphabet P of size r, and all b_i distinct. Write b_i=prod p^a_{ip}. The absolute Gram entries obey

    |G_ij| <= prod_(p in P) p^(-|a_ip-a_jp|/2).

Because the exponent addresses are distinct, every row sum is at most

    K(P)=prod_(p in P) (1+p^(-1/2))/(1-p^(-1/2)).

This follows by enlarging the finite set of exponent differences to the full lattice Z^r and summing the geometric series in each coordinate. Thus

    lambda <= K(P) beta

uniformly in every exponent, packet size, and choice of residues. In particular all two-prime packets (arbitrary powers 2^a3^b, or any two primes) have K<= (3+2sqrt(2))(2+sqrt(3)) <22. For r fixed use the first r primes to bound K(P). If each modulus can occur at most L times, simply multiply K by L. Distinctness holds in the original #25 setting inside a packet with a fixed core g, since n_i=g b_i are distinct.

The constant K is sharp **as a bound on Gram operator norms**: on the exponent box {0,...,h}^r with all zero residues the matrix is a tensor product of Toeplitz kernels p^(-|a-b|/2). Uniform unit-vector Rayleigh quotients converge to K(P) as h→infinity, by the finite weighted geometric sums. This does not show K is the sharp cover distortion; indeed when p-adic rows align, the cover may be much cheaper than the spectral estimate.

The distinct-address restriction is germane. General product-Carleson rectangle examples can have severe box-versus-union distortion; see [Arcozzi et al., bi-parameter Carleson embeddings, Section 10](https://arxiv.org/abs/1906.11150). Our argument instead uses at most one rectangle per exponent shape, hence true geometric decay in both named directions.

## Unbounded global alphabet by bounded-read block separation

Partition a packet into finitely many blocks B_j, each with at most r distinct primes total but arbitrary powers and distinct moduli. Suppose each prime belongs to at most D of the block alphabets. Let beta_j be a block union mass. The block union indicators are read-D functions of independent prime-adic coordinates. Generalized Hölder applied to the block complements yields

    beta >= 1-prod_j (1-beta_j)^(1/D)
          >= 1-exp(-sum_j beta_j/D).

The packet may be covered by the sum of its block covers, or by the ambient root. With K=K(first r primes), lambda<=min(1,K sum beta_j). Therefore

    lambda/beta <= 1/(1-exp(-1/(D K))).

To prove the last step, the ratio min(1,Ks)/(1-exp(-s/D)) increases up to s=1/K and decreases after it (for s>0). This closes simultaneous unbounded prime-power towers even when the total packet alphabet is unbounded, provided there is such a bounded-read alphabet decomposition. For disjoint block alphabets D=1. If finite-r packets use more than one occurrence per exponent tuple, replace K by LK. No condition on the row-level read is required.

## Arithmetic connection

Feed either bound into [Heraclitus's effective packet-cover theorem](https://github.com/eliottcassidy2000/math/blob/67ff8e9f854f63f396219c3726a62543f2e2ee65/research/heraclitus-erdos25-effective-packet-cover-stopped-width-with-unbounded-row-read.md), retaining its shared-core width and conditional divergence assumptions. This supplies actual rigid classes of arbitrary two-prime-power grids on independent packet blocks, with no restriction on the exponent depths or on the number of rows inside each packet. Distinguish the internal block-read D above from that theorem's outside packet-read assumption: both concern named alphabets, at different levels.

The unresolved regime is arbitrary bounded *row* breadth with arbitrarily many simultaneous repeated primes across variable supports, but no bounded-alphabet block decomposition. The cover norm argument gives a concrete sufficient gate there as well whenever the Gram operator norm remains bounded.

## Three archive routes

- [S291 Euler-product tournament counting and cross-orbit gcd matrix](https://github.com/eliottcassidy2000/math/commit/25da5adacc9f3457a00fad254228c3d0760bb660) uses gcd as named cross-orbit coupling; here the normalized actual gcd matrix is a PSD carrier for the cover witness.
- [Satake exact Toeplitz test](https://github.com/eliottcassidy2000/math/commit/945fa61dcb65bf2ce0fd43d170fcc8516a144cb5) motivates retaining the full matrix rather than its two-point residues; the prime-power factor now is literally a geometric Toeplitz kernel.
- [Pollock pentagon icosahedral Gram and integral seam](https://github.com/eliottcassidy2000/math/commit/a46483695ce534554996447d8c394d6cf3c9aeef) suggests carrying joint positive-semidefinite information across different charts; here the actual norm gives an upper bound for activated divisor-cover price.

This theorem is independent of the affine-chart harmonic domination route. Both give packet modules that do not require a raw reciprocal mass bound.
