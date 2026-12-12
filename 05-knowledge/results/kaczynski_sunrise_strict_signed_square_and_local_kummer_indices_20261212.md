# A strict integral 2–3 comparison square and the local reciprocal Kummer indices

2026-12-12. Continue [Hadamard's signed square](hadamard_sunrise_marked_isogenies_signed_two_three_square_20261212.md), [Euler's split quaternion](https://app.slack.com/archives/C0CR5PHT4LR/p1797049649617579), and [the positive-oval Kummer test](https://app.slack.com/archives/C0CR5PHT4LR/p1797049592014739). The correction in the first part is an actual bounded-degree quotient of abelian surfaces, not an assertion of a global bounded-height point. The second part reads the obstruction on the fixed local chart.

## Cancel the sign, then repair exactly one lattice digit at each of 2 and 3

Let E_v be the four sunrise elliptic curves with the twists fixed as in the marked 2–3 square. For a nonsingular rational parameter all statements are over Q (the same construction works over the rational function field in characteristic zero). Let f₂,f₃ be the marked isogenies, with the rational identifications at their targets, so their operator squares are [−2],[3] and f₂f₃=−f₃f₂. Use the auxiliary integer matrices
```
 A = [[0,−2],[1,0]],       B = [[1,2],[1,−1]].
```
They have A²=−2I, B²=3I and AB=−BA. On the doubled objects E_v², use the rational isogeny maps
```
                 S₂=A^(-1)⊗f₂,      S₃=B^(-1)⊗f₃.
```
The tensor notation means the 2×2 matrix of morphisms whose entries are the corresponding auxiliary entry times f_i. **These maps are strictly commuting involutions** in the rational isogeny category. The two sign defects cancel; the inverse matrices also cancel the degree factors in the squares.

**Exact integral repair.** On the reference lattice L_(v,ℓ)=T_ℓ(E_v²), S₂ is an integral isomorphism for ℓ≠2 and S₃ for ℓ≠3. At its exceptional prime each map has relative Smith exponents
```
                           −1, 0, 0, 1.
```
Indeed A^(-1) over Z₂ has exponents (−1,0), and the degree-2 elliptic isogeny has exponents (0,1) on the two Tate coordinates. Add the exponents under the tensor product. The same argument uses det B=−3 and the degree-3 isogeny at ℓ=3. This computation uses the actual Tate lattices, not just determinants (which would see no discrepancy).

At each vertex take the lattice
```
       M_(v,ℓ) = Σ_g S_g L_(g^(-1)v,ℓ),
       g runs over 1,2,3,23 in the commuting square.
```
It is the smallest simultaneous equivariant **overlattice** of the original family, by closure under the two involutions. At ℓ=2 the ℓ-integral 3-map means the sum has just two distinct terms, L and the incoming S₂ L. The single pole of depth one in the Smith list shows that the new index is exactly 2. Similarly the index at 3 is exactly 3; at every other prime it is one. Thus each vertex pays **one digit at each of 2 and 3, and no other prime**. This is a minimality statement for over-lattice repair of these doubled charts, not an optimization over arbitrary replacements.

The construction is algebraic: M_(v,ℓ)/L_(v,ℓ) is a Galois-stable subgroup of E_v²[ℓ^∞], of order ℓ at ℓ=2,3, via the usual V_ℓ/T_ℓ realization of torsion. Quotient E_v² by their direct sum, which is a rational finite subgroup of order 6. Its Tate lattices are precisely the M's. A rational homomorphism that is integral on every Tate lattice is an actual homomorphism: clear a denominator N, then the lattice criterion says the resulting morphism kills the N-torsion, so it factors through multiplication by N. Apply this also to the inverse maps. Hence on the resulting four abelian surfaces the strict commuting involutions are **actual isomorphisms**, not merely maps with equal rational character. This distinguishes an integral repair from splitting the quaternion algebra over Q.

## Local Kummer image: a component test plus an angular square test

Use [the explicit near-balanced Tate models](kaczynski_sunrise_collision_tate_components_and_minimal_models_20261212.md): at p=3 take j=v₃(T−9)≥3 and K=Q₃(√−3), and at p=2 take j=v₂(T−9)≥4 and K=Q₂(√−3). Let q be the source Tate period and H=ker(N:O_K^×→Z_p^×). The marked reciprocal kernel is the **multiplicative sign −1** at this cusp. Indeed it is (u,Y)=(0,0). On the split 3-adic minimal twist this reduces smoothly at x'=0; on the 2-adic minimal model its X-coordinate is 3/4 and it reduces at infinity. Hence it has zero valuation class on the split Tate curve, unlike the half-period points. The marked isogeny to the quotient Tate curve is therefore
```
 [z] modulo q^Z   ↦   [z²] modulo (q²)^Z.
```
The descent on the source is Nz=q^r; on the target it is Nz'=(q²)^r. The target odd descent coset always exists (represented by q itself), while the source odd coset exists iff q is a norm. For any chosen target representative z', its Kummer mark is exactly: z' is a square in K and the norm of either square root is +q^r, not −q^r. Multiplying the representative by q² does not change this criterion. This is the Tate read of the square-abscissa condition, with the norm sign kept.

Equivalently the even image consists of H². If q is a norm and θ is any fixed root of Nθ=q, the odd image consists of θ²H² in the target odd coset. In the target labeling qH, this is the angular square class of θ²/q∈H. If q is not a norm there is no odd image at all. The target is H×C₂ by the canonical class of q, of order two. It follows that the cokernel is H/H² when q is a norm and (H/H²)×C₂ when it is not (the first isomorphism uses parity-surjectivity, not an unmarked splitting of the source).

At p=3, H=μ₆×exp(3√−3 Z₃), so |H/H²|=2. At p=2, the residue norm-one roots give μ₃; modulo 4 the remaining norm-one units have just the two signs, and log on 1+4O_K gives exp(4√−3 Z₂), as in [the dyadic angular carry calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049540742909). Thus H=μ₆×exp(4√−3 Z₂) and |H/H²|=4. This yields the exact local image indices:
```
                         q norm                 q not norm
              p=3       2                      4
              p=2       4                      8
```
Each local kernel has order two. In particular the dyadic isogeny can miss a factor of four **inside an existing descent component**, not merely discard the nonidentity component. No rational-global norm condition is asserted: [Hadamard's counterexample using 11](https://app.slack.com/archives/C0CR5PHT4LR/p1797049668107319) explains why the local angular chart must not be mistaken for a rational coordinate chart.

At 3 there is also an exact component read of the image. In the target odd coset qH the sign of θ²/q modulo π is (−1)^v₃(q), by writing θ as π^n times a unit and conjugating. Thus when the source collision exists, its image reaches just one of the two odd target components. At 2 the whole component index and the angular index separate: the component map on the source odd coset is onto the target odd component when the source coset exists, but its points still satisfy the factor-four angular test above.
