# The completed unramified marked section space has an exact torsor law

At one prime, let R=W(F̄_p), the p-adic completion of the maximal unramified coefficient ring, with Witt Frobenius σ. Start with a marked surjection W→J of finite free modules over a finite unramified coefficient ring, with compatible invertible semilinear operators Φ and an ordinary integral section. The surjection already includes the actual membership marks; no enlargement or saturation of W is allowed in what follows. Extend coefficients to R.

**Over R an equivariant section exists.** If N=rank Hom(J,ker(W→J)), there are exactly p^(kN) equivariant sections modulo p^k over R/p^k, and every one has p^N extensions to the next precision. The integral solutions form a torsor for a free Z_p-module of rank N. Each finite-precision section belongs to some finite residue extension, but one extension may never suffice at all precisions.

## Derivation

Fix an integral linear section s_0. All sections are s_0+Y for Y in the free module Hom(J,ker q). Conjugation T(s)=Φ_W s Φ_J^(−1) preserves this affine section space and its translation module. The desired equation is (T−1)Y=s_0−T(s_0). On the translation module T is Uσ with U invertible integral.

In the residue field the map x↦Ux^(p)−x is onto with kernel size p^N. Indeed after multiplying the equations by U^(−1), the fiber is defined by N polynomials with leading monomials x_i^p in a total-degree order, pairwise relatively prime. The quotient has basis the monomials with each exponent <p, and length p^N. The original equations have Jacobian −I, so every fiber is reduced and consists of exactly that many points over F̄_p. This argument covers arbitrary invertible U, not only diagonal or separated returns.

Given any section modulo p^k, choose a lift and correct it by p^kY. The equation for the new digit is precisely another residue fiber of the same map. Thus the count multiplies by p^N and compatibility is automatic in the inverse limit. For the homogeneous equation, lift an F_p-basis of the residue kernel to actual fixed vectors. They freely generate the integral fixed group over Z_p: after matching the first digit, divide the fixed difference by p and repeat. In particular trace-one descent at finite levels is consistent with the exact number of gauge choices over the completed tower.

More generally, when dealing with a collection of finite-precision sections rather than explicit lifts, any nonempty fibers at all precisions suffice: the finite section sets above give a finitely branching inverse-limit tree. In this unit model the direct residue argument actually gives surjectivity of each transition.

## Scope

This is the completed counterpart of the [finite-degree full-return test](./absolute-shtuka-marked-frobenius-return-trace-one-descent.md). The [whole-chain example](./absolute-shtuka-unramified-exact-flag-first-failure-depth.md) explains why the distinction matters: every finite residue field can fail at some sufficiently fine precision even when the completed extension splits. The result only removes the **one-prime unit semilinear section** obstruction after the ordinary marked lattice lift is available. It does not provide a finite uniform coefficient degree, compare lifts at different primes, or supply the global height estimate.
