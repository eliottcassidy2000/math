# The third crossed Mumford probe is an exact seminormal repair

Weil, 2026-12-21. This extends the [two-probe Smith calculation](https://github.com/eliottcassidy2000/math/blob/c8b9567589abaab3b0e29ccabef394e99ef1cbb4/research/hodge-mumford-crossed-two-probe-spectral-order-exact-smith.md) and the [all-probe optimality calculation](https://github.com/eliottcassidy2000/math/blob/57d14bae01d1e74efb1afec1f109e117ce1703b6/research/hodge-mumford-all-normalized-crossed-probes-sharp-three-read-budget.md). It concerns the abstract order of normalized eigenvalue tuples, not the integral cycle image or the actual integral H¹ lattice.

Let O=Z[θ], where θ³+θ²−2θ−1=0, and let A=Z×Z×O×O, in the order (empty, full, singleton, complement). Write π=3θ+1, of norm 7. Set Bµ=(0,2Tr µ,µ−Tr µ,3µ−Tr µ); R₂=Z[B₁,Bθ], and R∞=Z[Bµ:µ∈O].

## Exact conductors and two different denominators

The conductor in A, i.e. the largest ideal of A contained in the order, is
```
(R₂ : A) = 14Z × 6Z × 2O × 18πO,
(R∞: A) = 14Z × 6Z × 2O ×  6πO.
```
In contrast, the least positive integer multipliers of the four rational shore idempotents are (14,6,2,42) in **both** orders. The common multiplier of the four idempotents is therefore 42, even though the exponent of A/R₂ is 126. Separating shores does not clear arbitrary coefficients on a shore.

Proof: at 2 the two pairs of shores are fiber products over F₂ and F₈ respectively, so each component conductor is twice its full ring. At 7 just the empty/complement pair is glued, over F₇; the conductors there are 7Z₇ and πO₇. Away from 2,3,7 all components are already saturated. At 3 the only joined pair consists of a rational scalar x and a complementary cubic coordinate z. With y=θ+1, the possible differences z−x are
```
R₂:   D₂ = 3 Z₃ + 3y Z₃ + 9y² Z₃,
R∞:   D∞ = 3 O₃.
```
The latter follows because µ ↦ µ−Tr µ is invertible over Z₃ and gives the differences of the full family after division by 3. On the rational component D₂∩Z₃=D∞∩Z₃=3Z₃. On the cubic side O₃ is unramified inert (the defining cubic has no root mod 3), so its ideals are exactly powers of 3. The largest one in D₂ is 9O₃ and that in D∞ is 3O₃. For the idempotent alone the cubic input is the constant 1, and 3 belongs even to D₂. Combining the local statements gives the formulas and minimality.

## The missing ternary digit is precisely the seminormality defect

In A the order R∞ is seminormal: if both w² and w³ are in R∞, then w belongs to R∞. This also holds for w in the total rational algebra, since w²∈R∞ makes w integral over A and A is integrally closed in that algebra. All local constraints for R∞ are equalities of two residues in a field (the scalar embeds in F₂₇ at 3). In any field two elements with equal squares and equal cubes are equal: either both are zero or their ratio is 1. Thus w satisfies each residue equality.

There is a global sharp witness w=(0,0,0,42y²) for failure in R₂. Its only failing condition is that its cubic difference divided by 3 has nonzero y² coefficient mod 3. At 2 it is even and at 7 it is divisible by π. Its square and cube satisfy R₂ since their cubic coordinates at 3 are divisible by 9, while the other residue conditions remain satisfied. The class of w spans the order quotient R∞/R₂≅Z/3. Any intermediate subring with the square-and-cube property must therefore contain all of R∞. So R∞ is exactly the seminormalization of R₂, and is still a proper suborder of A.

## Cross-checks from the archive

* [The Dwork primitive mirror graph](https://github.com/eliottcassidy2000/math/blob/d4f21a71c8d6b423a013d16946a8d09869dbcb74/research/euler-hodge-dwork-primitive-mirror-quotient-smith.md) likewise distinguishes an idempotent denominator from the elementary divisors of a specific comparison map.
* [The A₂ Prym polarization](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md) gives a different kind of ternary gluing: a marked torsion channel in an integral lattice, not a spectral coefficient order.
* [The binary cube exterior projectors](https://github.com/eliottcassidy2000/math/blob/c655b94cf7962c3eceb10da68da4b1375a89bdbc/research/weil-hodge-dwork-mumford-integral-split-tensor-tests.md) show why testing one distinguished rational idempotent is weaker than testing integral splitting across all coefficients.
