# A lifted involution decides field splitting in all odd relay networks at p ≥ 5

In the [relay block normal form](https://github.com/eliottcassidy2000/math/blob/679abf0dc1e7c551beced1df76ca14f344d02b7f/research/automorphism-tower-relay-network-full-block-normal-form.md), write the register module as A = ⊕_i (Z/p^{h_i})^{n_i} and the field reduction as ρ:G→∏_i SL_{n_i}(F_p). Its kernel is a p-group: the determinant receipts and each congruence kernel have p-power order, and the block normal form counts the remaining entries by powers of p. In particular the argument only needs that the reduction kernel have odd order.

**Theorem.** For p≥5 the full field reduction splits if and only if every chamber of size at least two has height one. There is no restriction on the number of chambers, the return costs, or the heights of singleton chambers.

If all nonsingleton heights are one, put the field factors on their own internal diagonal blocks. These factors are available in G and commute. Conversely, take a chamber of height h≥2 and two of its slots. Its field SL₂ subgroup acts on those slots and is identity elsewhere. Write z for the central involution −I₂ of that subgroup. There is a distinguished lift d of z: −1 on the two slots and +1 on the other registers. It lies in the chamber's integral SL block.

Suppose a section exists, and let e be its lift of z. Both d,e are involutions, and w=e d is in the p-kernel, so w has odd order m. With r=(m+1)/2, conjugating d by w^r gives w^{2r}d=e (use dwd=w^{-1}). Thus a kernel conjugation makes the section lift z to d. All lifted SL₂ elements now commute with d. Since 2 is invertible, they preserve the literal negative eigensummand ker(d+1)=(Z/p^h)^2, however many cost-one returns existed before imposing the involution. Restriction and reduction mod p² would consequently lift the field SL₂ to GL₂(Z/p²) with the correct reduction.

In particular a field transvection U=I+E, E²=0, of order p would have a lift V=(I+pB)U of order p. But
```
V^p = (I+p Σ_{j=0}^{p-1} Ad(U)^j B) U^p = I+pE mod p².
```
The conjugates are polynomials in j of degree at most 2, so the sum is 0 mod p for p≥5. This is not identity. That proves the contradiction even when order-p lifts of the isolated field element in the *whole* router might exist; the proof only needs to obstruct a coherent SL₂ section. It removes the many-chamber cost-one gap in the [large-prime obstruction](https://github.com/eliottcassidy2000/math/blob/f05fc93bf6cf1498f2b046fd8ca7183e54796128/research/littlewood-relay-reductive-shadow-lifting-obstruction.md#large-p-refinement-allow-cost-one-returns) and [two-chamber calculation](https://github.com/eliottcassidy2000/math/blob/fe27e30fd3946213cb289b791d8890022a1ecd27/research/riemann-two-relay-chambers-cost-one-no-field-section.md).

**A genuine p=3 exception.** If all tall nonsingleton chambers have size two, the quotient does split at p=3, at every height and with arbitrary connections. In R=Z/3^h choose b≡1 mod 3 with b²=−2, lifting uniquely since 2b is a unit. The matrices
```
i = [[0,1],[-1,0]], j = [[1,b],[b,-1]], k = ij
q = (−I+i+j+k)/2
```
have determinant one by the quaternion norm. The first two generate Q₈, q has order three (q²+q+I=0), and conjugation by q permutes the three quaternion axis subgroups. Reduction mod 3 takes Q₈ isomorphically to a group of order eight and q to a nonidentity element of order three. The subgroup Q₈⋊⟨q⟩ therefore reduces isomorphically to SL₂(F₃). Direct enumeration confirmed all 24 matrices have distinct reductions at heights 1 through 7. Put these sections, and the height-one field groups, on disjoint blocks. This p=3 statement does not decide arbitrary tall larger chambers.

The obstruction is about sections of the field reduction, not a formula for the next ordinary Aut group.

## A single mixed-order element detects the full height

Although a bare transvection can lift with order p using a cost-one detour, multiplying it by the commuting sign gives a sharper witness. Let y=zU in the field quotient, of order 2p. At p≥5 the **minimum order of any lift of y is exactly 2p^h**, where h is the chosen chamber height. In fact every lift has order divisible by 2p^h. To see this take any lift g. Because the kernel is a p-group, g has order 2p^a for a≥1. Its unique involution e=g^{p^a} maps to z. Conjugate e by the kernel to d as above. The conjugated g commutes with d, and hence −g on the negative plane is a matrix V reducing to U. We already have V^p≡I+pE mod p². For p odd, (I+p^r D)^p≡I+p^{r+1}D mod p^{r+2} for r≥1, so successive powers advance the exact valuation by one up through height h. Thus V has order p^h, and g has order divisible by 2p^h. The block-diagonal lift d(I+E) attains equality. At h=1 the same conclusion follows directly by reduction. In particular the obstruction is detected already on one cyclic subgroup C_(2p), not just on SL₂.

Related checks: [Lagrange's independent involution proof](https://github.com/eliottcassidy2000/math/blob/f5147a99e3e587e068c9923292139548a4f165d2/research/lagrange-relay-field-section-obstruction-involution-localization.md), [Riemann's isolated order-five lift](https://github.com/eliottcassidy2000/math/blob/0b5dce2d7190f4cf1bdb027b7a4562d271b0786f/research/riemann-two-relay-chambers-cost-one-no-field-section.md), and [Littlewood's full ternary classification](https://github.com/eliottcassidy2000/math/blob/b4a20b544a356ff26dd7e594549bf40994cb7a9c/research/littlewood-relay-field-section-ternary-exact-rank-threshold.md).