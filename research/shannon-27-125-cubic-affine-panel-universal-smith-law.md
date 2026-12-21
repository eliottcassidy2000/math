# The 27-to-125 bridge: general ternary/quinary cubic-panel Smith law

Extend the archived [125 affine panels](../05-knowledge/results/moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md), [27 planar cubic lattice projection](../05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md), and [five-adic Pollock chart](../05-knowledge/results/pollock_fixed_total_exact_five_adic_ramified_chart_20261210.md). This proves the full integral transfer spectrum for the same cubic panel construction at *every prime*, rather than comparing only two numerical cases.

Let p be prime and C be the p³-by-p³ binary bipartite incidence matrix, with point labels (x,z)∈F_p²×F_p and affine-plane labels (a,c)∈F_p²×F_p, and arc xy iff z=a·x+c. The 125 case p=5 is the archived candidate Moore-57 orbit crossing block; no existence hypothesis is needed to construct the matrix.

**Theorem.** Its integer Smith factors are
- 1, multiplicity binom(p+2,3);
- p, multiplicity p³+1−2 binom(p+2,3);
- p², multiplicity binom(p,3);
- 0, multiplicity p²−1.

Thus the exact small prime bridge is
p=3: size 27, rank 19, Smith counts (10,8,1,8);
p=5: size 125, rank 101, Smith counts (35,56,10,24).
These counts are ordered (unit, first carry, second carry, genuine kernel). The 27 chart has one second-precision direction, the 125 chart ten. This separates p³ sites from projection saturation depth: neither panel needs a third p-power Smith digit, even though the full hypothetical Moore eigenlattice has a separate global 125-channel.

## Rational rank and modular rank

Let D be block diagonal of p² copies of J_p; grouping points by their fixed x. Two points on distinct columns share p crossing neighbors, two distinct points in one column share none. Hence
CC^T=p² I+p(J−D).
For either panel the true kernel K is the column-constant vectors whose total coefficient sum over columns is zero, rank p²−1. The real nonzero singular values of C are p of multiplicity W=p²(p−1) (within-column contrasts), and p² once (all constants). Thus rank R=W+1.

Over F_p the rows are functions 1−(z−a·x−c)^(p−1) of three output variables. Their monomials of total degree ≤p−1 number binom(p+2,3). Each coefficient function on the input is, up to a nonzero scalar, a distinct monomial x₁^i x₂^j z^(p−1−i−j−k), apart from replacing the constant-output coefficient by 1−z^(p−1). All binomial/multinomial coefficients of total p−1 are units mod p. These coefficient polynomials are independent as functions on F_p³ because each coordinate degree is <p. The constant-output replacement preserves independence (the z^(p−1) term is unique). This proves the stated mod-p rank u.

## Exact torsion exponent and volume

Let Y=K^⊥∩Z^(p³) be the saturated image lattice, i.e. integer vectors with the same sum s on every column. The all-ones vector is in im C: use the indicator of one full slope column, every row has exactly one incident label in that column. For y∈Y,
CC^T y=p² y+p(p²−1)s·1.
Hence p²y∈im C, so all nonzero Smith factors are 1,p,p², with no other prime.

To read their total exponent, the integral kernel basis consists of differences between each column indicator and a reference column indicator. Its Gram matrix is p(I+J) of size p²−1, determinant p^(p²+1). The saturated orthogonal complement Y has the same squared covolume (complementary primitive lattices in Z^(p³)); the projection of the domain lattice onto its own kernel complement is the dual of Y there, of reciprocal covolume. This follows by extending a primitive basis to an integral basis and dualizing, or by the saturated rational orthogonal splitting. The index [Y:im C] is therefore the nonzero singular-value product divided by the product of the two complementary kernel covolumes:
p^(W+2) / p^(p²+1) = p^(W−p²+1).
The Smith exponent sum is W−p²+1. If v,w count p,p² factors, v+w=R−u and v+2w=W−p²+1, yielding w=u−p²=binom(p,3), and v=p³+1−2u.

## What changes from 27 to 125?

The 3³ panel and 5³ panel are the same bilinear affine-geometry construction, with exact residue and integral spectra now given uniformly. The ternary 27 geometry also has the planar unit-distance cube realization and C27→C9→C3 quotient clocks, but these are different graphs (the affine panel has degree p², not degree two). The p=5 panel is a meaningful candidate crossing quotient for the degree-57 equitable-halves model; the old Pollock local cubic ramification also loses three output digits per central rescaling by 5. Neither of those facts follows merely by knowing the panel's kernel. The present theorem supplies the exact arithmetic comparison between the two cube sizes, not a proof that their unrelated problems are equivalent.

For p=3 the second carry count one echoes the named planar ternary chart, and at p=5 the second carry count ten is binom(5,3)=binom(5,2), the edges of the Petersen/K5 pair dictionary. This equality is a combinatorial index identity, not identification of the panel torsion basis with Petersen vertices. The two panel sizes contribute explicit rank/kernel counts rather than unexplained numerical coincidences.
