# Inversion over an arbitrary odd abelian kernel separates odd scalar and binary Schur defects

Let K be a finite abelian group of odd order, k≥2, and (G=K\rtimes C_{2^k}), with the complement generator acting by inversion. Write M for maximal scalar Frobenius order, L for rational-valued virtual complex characters, and R for virtual characters of actual rational representations. Then
$$
M_G/L_G\cong (M_K/L_K)^k,qquad
M_G/R_G\cong (M_K/L_K)^k\oplus(\mathbb Z/2)^B,
$$
where (V(J)) denotes the number of cyclic subgroups of J including the trivial one, and
`B=V(K)−1 + Σ_(p| |K|) (V(K_p)−1)·max(0,k−ν_p)`.
Here (K_p) is the primary subgroup at p and ν_p is the [finite-place cutoff](https://github.com/eliottcassidy2000/math/blob/ed2aad71466e31b9c7cc421dd2121a771c797615/research/scalar-metacyclic-inversion-power-two-complement-schur-spectrum.md). The odd scalar defect of K and the binary descent bits are genuinely independent by primary decomposition. For example (K=C_3^2,k=4) gives ((\mathbb Z/3)^4\oplus(\mathbb Z/2)^8). The [cyclic-kernel result](https://github.com/eliottcassidy2000/math/blob/db74c60e8a96590fbc45dbd142cef08debbb26f8/research/scalar-inversion-composite-kernel-schur-prime-power-conductors.md) is the case in which the odd scalar part is zero.

## Marks and the index-two restriction

The inside subgroup (H=K\times\langle b^2\rangle) has the full rational cyclic-subgroup mark grid of that abelian product. Conjugation by b inverts the odd component and leaves the 2-component fixed: this sends any generator in the grid to a power of itself (by CRT on odd and even orders), so it merges no two rational H-marks. All outside elements conjugate into odd powers of b, since doubling on K is bijective; they give just one additional mark.

The rational orbit sums of nonlinear characters are induced from the nontrivial odd characters of H. Each restricts to the complete corresponding orbit sum on H, with coefficient one: inversion pairs two different odd characters in the same Galois orbit, and induction and restriction reunite each pair exactly once. These orbit sums vanish at the outside mark. Pure complement characters are inflated from (C_{2^k}).

At any odd prime, M_G restricts onto M_H, since only odd prime power maps matter there and the outside mark is fixed for those primes. Restriction of L_G onto L_H is surjective locally, using the nonlinear orbit sums and complement restriction (at worst a factor of two in the latter, a unit at odd primes). The kernel coordinate at the outside mark is already in L_G locally: the inflated character 1−sgn vanishes on H and equals two outside. Hence the arbitrary outside value causes no odd defect. At the given odd prime, the defect of H is **k copies** of the corresponding defect of K, since the cyclic complement subgroup has k rational marks and its determinant is a power of two. The [abelian index and exponent formulas](https://github.com/eliottcassidy2000/math/blob/a9c805921f7b5f03e266581982d9bb606722a55e/research/scalar-abelian-character-defect-exact-index-and-exponent.md) give exact invariants of this remaining odd lattice when needed.

At 2 the only longer incoming chain in M_G compared with M_H is the pure 2-chain attached to the extra outside node. In particular restriction to H lies in M_H, which equals L_H **locally at 2**: K has odd character evaluation determinant, and the cyclic 2-chain saturates. Subtract the nonlinear orbit sums to remove the nontrivial odd character coefficients of that restriction over Z₂. The remaining inside tuple is odd-independent, and with the outside value it is exactly the restriction to the cyclic complement. Its inherited congruences are the cyclic depth congruences there; it is filled by an inflated cyclic character. Hence M_G=L_G locally at 2.

## Descent bits

For every nontrivial Galois orbit of odd kernel characters, let e>1 be their common order. Its evaluation uses the field Q(ζ_e); pairing with the 2-adic complement parameter of order (2^j) produces exactly the same quadratic cyclic algebra as in the odd cyclic-kernel result. The calculation depends on e and j, not on other factors of K. At j=1 there is one real obstruction for every such odd orbit. At higher j the finite bits occur only on prime-power e (for mixed e the single inversion automorphism is not in inertia at any finite place); the cutoff is ν_p. Odd orbits correspond to cyclic subgroups of the character group, abstractly isomorphic to K. Thus the total count is the stated B; the quotient (L_G/R_G) is elementary 2 on distinct orbit coordinates. The extension by the odd scalar quotient splits as a decomposition by prime support. The result is scalar and does not imply a projective or global comparison lift.
