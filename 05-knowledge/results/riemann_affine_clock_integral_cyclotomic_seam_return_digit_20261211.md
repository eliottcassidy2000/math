# One integral seam changes the affine clock's return by one p-adic digit

Integral continuation of the [rank 3→5 affine return calculation](https://github.com/eliottcassidy2000/math/blob/37fa49ccfa3e120a1a247aa9389a93d55aba6dc4/05-knowledge/results/riemann_noncommuting_clock_norm_rank_three_to_five_hodge_petersen_20261211.md). It is an exact comparison of lattices on one finite clock. It does not lift the formal level-11 companion comparison across primes.

Let p be odd, U=C_p act by translation on a p-address deck, and H=F_p^× act by scaling. Set G=U⋊H. The G-equivariant return on any target M is built from a point operator in End(M)^H, summed over translation conjugates. Write ζ for a primitive pth root of unity, O=Z_p[ζ], and π=ζ−1. On the cyclotomic target O, U acts by multiplication by ζ and H by the cyclotomic Galois action.

**Theorem.** On O the translation return image is precisely multiplication by πO. Retaining H collapses this to multiplication by pZ_p. These statements also hold after reducing modulo p^a, with the ideals read in the corresponding quotient. For the full rank-p target, the split lattice Z_p⊕O still needs scalar p for an unmarked identity return, while the permutation lattice Z_p[C_p] admits the identity. These targets agree over Q_p and differ by an index-p seam.

## Translation transfer computes the inverse different

Any Z_p-linear endomorphism is a sum of rank-one maps x↦a Tr(bx), with a∈O and b in the trace dual of O. For one such map, its translation norm is
```
∑_(j mod p) ζ^j a Tr(b ζ^(−j)x) = p a b x.
```
Indeed, expand the trace over embeddings ζ↦ζ^c. The sum of ζ^[j(1−c)] is zero unless c=1, where it is p. The trace dual is (Φ_p'(ζ))⁻¹O. For completeness, the trace of r(ζ)/Φ_p'(ζ) for a reduced polynomial r is the coefficient of t^(p−2) in r(t), by Lagrange interpolation at the conjugates. The pairing using that coefficient after multiplying two polynomials modulo Φ_p is perfect on the power basis: below the antidiagonal entries vanish and on it they are one. This gives the trace-dual formula directly. Finally Φ_p'(ζ)=p ζ^(−1)/(ζ−1), proving that p times the trace dual is πO. Every multiplier in that ideal is attained, not just an upper bound.

The affine return is the H-invariant part of this image. To see surjectivity onto invariants, average a preimage over H; its order p−1 is a unit and conjugation by H permutes the norm summands. Since O^H=Z_p, one obtains (πO)^H=πO∩Z_p=pZ_p. Reduction modulo p^a introduces no additional images: linear maps lift in the power basis, H-equivariance lifts by averaging, and the integral norm commutes with reduction. In particular at p=5 the rank-four target's affine return is zero at the first digit, and is exactly the multiples of 5 at every deeper read.

## The unsplit permutation lattice repairs the whole digit

The augmentation/evaluation map on R=Z_p[C_p],
```
f ↦ (f(1),f(ζ)),
```
embeds it in Z_p⊕O with image {(u,v): u≡v mod π}, comparing u mod p with v mod π. Indeed any v has a polynomial representative, whose augmentation then agrees with u mod p; adding a multiple of 1+t+…+t^(p−1) adjusts the augmentation by any multiple of p without changing v (here t is the group generator). Both components are stable under the affine action. Thus the rational projector decomposition is separated by exactly one residual identification.

On the split lattice the diagonal trivial block has norm image pZ_p, and the cyclotomic block has image πO (or pZ_p with H retained). Off-diagonal terms give zero norm: the invariant maps from the trivial block to O vanish, and those from O to the trivial block factor through p-torsion coinvariants and therefore vanish over Z_p. Hence in the full affine case the return image is exactly the diagonal pZ_p⊕pZ_p. The least integer making a scalar return on the split lattice is p. The non-split lattice R has the standard coordinate projections on its p permutation addresses; they are permuted under all of G and sum to one. Thus a unit return on the glued lattice is destroyed by rationally harmless splitting. For p=5 the same identity on R can be obtained from unmarked Petersen pairs via the endpoint sum divided by 4, which remains an integral unit.

The cyclotomic and split calculations were replayed modulo 125 at p=5 by applying both averaging operators to the 16 matrix units in the power basis of O. The translation multipliers include 1−ζ; after summing over the four scalings all off-diagonal units give zero and each diagonal unit gives scalar 5. The factor p−1 between summing and averaging is a unit.
