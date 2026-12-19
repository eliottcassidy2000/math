# One shared bank of Smith blocks for every affine return order

The [finite marked-Smith census](./absolute-shtuka-affine-period-distribution-marked-smith.md) computes periods by separate tests for each allowed prime-to-p divisor. All those tests share a canonical decomposition. Split off the prime-to-p part of the **one** homogeneous affine return, then read a fixed list of p-power operators on its exact-order summands. To test any given prime-to-p divisor, retain just the summands whose orders divide it. Thus neither new matrix powers nor a new Hensel decomposition are needed for each divisor.

Let M∈GL_(d+1)(Z_p) be the homogeneous matrix of the persistent affine return, with last-coordinate functional ℓ satisfying ℓM=ℓ. Put η=1 for odd p and η=2 at p=2. Write its order modulo p^η as u p^s with p∤u. The discussion for d=0 reduces to the single fixed point.

## Canonical prime-to-p factor and exact-order pieces

There is a commuting factorization M=S U with S^u=I and U reducing to p-power order modulo every p^k. Construct S by taking, at each precision, M to an exponent congruent to 1 modulo u and to 0 modulo a sufficiently large p-power. These reductions are independent of the choice once that p-power contains the p-part of the order at this precision. The orders at higher precision have the same prime-to-p part u, so the choices are compatible. Set U=S^(-1)M. All these maps preserve ℓ.

Use the pairwise coprime factors Φ_b(X) of X^u−1 over Z_p for b|u. Their reductions are pairwise coprime since p∤u. Bézout gives the integral direct sum
```
L=⊕_(b|u) L_b,    L_b=ker Φ_b(S).
```
On L_b, S^D−I is zero for b|D and invertible otherwise, by the orders of the residual roots. Each block is stable under U. For b>1, ℓ vanishes there because S−I is invertible there. Thus the single affine coordinate ℓ=1 lives entirely in L_1, and L_b for b>1 are ordinary unrestricted vector registers.

For a requested return D p^j (D|u), the fixed-vector equation on L_b forces zero modulo p^k if b does not divide D. Indeed S^(D p^j) has no residual eigenvalue 1 there, and its product with the commuting residual p-element U^(D p^j) still has no eigenvalue 1. If b|D the equation is simply U^(D p^j)v=v. The prime-to-p powers D and u give identical fixed sets of U^(p^j) at every precision, because it is a p-element. Equivalently, their geometric sum quotients are units on the unipotent residual block. So every allowed divisor uses the same marked operator
```
Q_j = M^(u p^j)−I
```
on its retained blocks. That is the shared list of powers, not merely a reduction in counting time.

## Count all fixed points from these blockwise tests

For 0≤j≤s read Q_j once per block. On L_1 keep the affine slice ℓ=1 and its inhomogeneous column; on the other blocks read the homogeneous Smith factors. If j>s use Q_s at reduced precision h=max(0,k−j+s), with p^((k−h)b_*) extra free digits on a block of free rank b_* (subtract one from the rank on the affine slice). This uses the exact vector valuation growth for the near-identity M^(u p^s). For j≤s take h=k. A rejected affine Smith condition makes the whole count zero. Otherwise multiply the counts for b|D; all omitted blocks have the unique zero vector. Ordinary divisor subtraction gives exact period counts and dividing by period gives the number of orbits.

This also gives a useful description before counting: for a marked point, its prime-to-p period part is the lcm of the indices b of its **nonzero** residual blocks modulo p^k, while its p-power part is the largest of the blockwise p-power periods. Under the uniform law on the affine register these blockwise coordinates are independent; they are not independent if one conditions on a named total period. The affine translation can affect only the b=1 block.

For example at p=7 take scalar Teichmüller returns of orders 2 and 3 on one coordinate each, and a translation x↦x+1 on a third coordinate. At every precision k the p-power factor is exactly 7^k. The tame factor is 1,2,3,6 according as neither, only the order-2 coordinate, only the order-3 coordinate, or both are nonzero mod 7^k. The corresponding point counts are 7^k times 1, (7^k−1), (7^k−1), (7^k−1)^2. A coordinate becoming zero at lower precision changes its tame period even though the common return order is unchanged.

## Archive connections

- [Golay's two marked cyclic faces](../05-knowledge/results/riemann_golay23_cyclic_face_torus_and_sharp_paley_thinning_20261212.md) preserve named components before quotienting; here exact-order components must be retained before selecting a divisor.
- [Aliquot divisor-term grammar](../05-knowledge/results/session83_aliquot_divisor_grammar_20261028/README.md) separates term classes before taking a combined total. Here divisor inclusion is precisely the product of retained independent blocks, rather than a determinant of the unmarked full matrix.
- [Integral observer synthesis](../05-knowledge/results/session63_integral_observers_root_arrangements_20261025/SYNTHESIS.md) distinguishes a numerical report from a marked comparison; in this theorem only the b=1 block can see the affine forcing, and its Smith test must retain it.

This is a one-prime affine return theorem, not an arithmetic construction across primes.
