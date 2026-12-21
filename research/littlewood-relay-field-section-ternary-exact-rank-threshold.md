# The ternary relay's field quotient splits exactly below thick rank three

At p=3, the canonical quotient of an arbitrary elementary relay group by its normal 3-core splits **if and only if every zero-cost chamber of rank at least three has height one**. Thus a height-two rank-two chamber is a genuine exception to the [p≥5 result](littlewood-relay-field-section-complete-odd-prime-obstruction.md). There is no condition on the number of chambers or on cost-one returns.

## Rank at least three: normalize a hypothetical section

For L=SL_n(F₃), n≥3, H¹ on the natural, dual and trivial modules vanishes. The group is perfect by elementary commutator relations, giving the trivial-module result. For natural and dual cocycles kill the restriction to the diagonal sign torus by averaging. At n≥4 the commuting sign subgroup with d_i=d_j has no fixed vector, because every coordinate can be negated by an even sign change that respects this relation. Hence all root transvection values vanish as before.

At n=3 the commuting sign subgroup instead allows c(t_ij) only on the remaining coordinate. It still gives no actual cocycle. For example write c(t₁₂)=a e₃ and c(t₂₃)=b e₁, with t_ij=I+E_ij. Apply the cocycle identity to t₁₂ t₂₃ t₁₂⁻¹ t₂₃⁻¹=t₁₃: the result is −a(e₂+e₁). The commuting sign subgroup for t₁₃ permits only an e₂ coordinate, forcing a=0. Relabel the three distinct indices to kill every root value. The dual assertion follows by the inverse-transpose automorphism, which interchanges natural and dual. This proves all three tests.

A section restricted to one rank ≥3 factor can now be conjugated to remove every off-block entry modulo 3 by the [strict block filtration argument](littlewood-relay-field-section-complete-odd-prime-obstruction.md). At each stage the quotient consists only of copies of those three tested modules: the chosen SL acts on at most one end of each cross block. Conjugation lifts to the integral relay group.

## Two commuting roots rule out a thick rank-three chamber

Suppose its height is at least two and choose two commuting roots t₁₂ and t₁₃ in its field SL. Under the normalized section their lifts have compatible representatives I+E₁₂+3A and I+E₁₃+3B. Commutativity modulo 9 gives
```
[E₁₂,B]+[A,E₁₃]=0 mod 3
```
on the chamber block. At entry (2,3), the equation is A₂₁=0 mod 3. But the cube of the first lift on that block is
```
I+3(E₁₂+E₁₂ A E₁₂)=I+3(1+A₂₁)E₁₂ mod 9,
```
which is nontrivial. The formula follows by expanding (I+X)^3 at X=E₁₂+3A and retaining at most one correction; no intermediate off-block term can contribute at this precision because off-block entries are 0 mod 3. Thus there is no section for a thick chamber of rank at least three. This uses the commutation of two lifts, not the false assertion that every isolated ternary transvection lift has order nine.

## Rank two: an integral section at every height

Over Z₃ take i=[[0,1],[-1,0]], j=[[1,b],[b,−1]], with b²=−2, b≡1 mod 3 (Hensel). Then i²=j²=−I and ij=−ji. Set k=ij, q=(−I+i+j+k)/2. The quaternion identities give q³=I, q≠I, and conjugation by q cyclically permutes the three quaternion axes (up to reversing the ordering convention). All these matrices have determinant one: for a quaternion linear combination the determinant is its usual norm, so q's is 1. They generate Q₈⋊C₃. The reductions of the basis I,i,j,k are linearly independent (their pairwise trace pairing is diagonal with nonzero entries), and so the reduced Q₈ still has order eight and q does not reduce to identity. It follows that the generated group reduces isomorphically onto SL₂(F₃), which has order 24. Reducing at any height gives a section inside SL₂(Z/3^h).

If all larger chambers have height one, take their internal field SL groups, the just-constructed rank-two sections, and no group on singleton chambers. They commute in distinct blocks and provide a section of the entire shadow. This is the full p=3 criterion for the finite relay group; no claim about p=2 or the ordinary Aut tower follows.