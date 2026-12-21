# The mixed 11→5 clock has an intrinsic 4+1 output split

Use the [actual mixed third group](https://github.com/eliottcassidy2000/math/blob/f626826f3463661a3b8ac45983c3e985e818519f/research/heraclitus-parallel-5-11-timers-cross-shear-splits-then-rank-two.md), at 5-height T≥2. Let G₃ be that group, P=O₅(G₃), and V=[P,P]. The [one-switch calculation](https://github.com/eliottcassidy2000/math/blob/18bb5abf13cfe4232f80baf81cdd69a06b68f9a9/research/hardy-parallel-5-11-third-rung-characteristic-pcore-switch.md) gives five output coordinates. We show that the whole next ordinary group preserves a canonical decomposition V=L⊕D₀ of dimensions 4 and 1, and its induced action is **exactly** GL₄(F₅)×F₅^×. In particular the fifth line cannot mix with the others even at T=2, where a power test inside P cannot distinguish any of the outputs.

## Read the split from inner conjugation, not from the chosen cyclic coordinates

The mixed shore is H=N⋊Aut(A), A=C_(5^T)×C₅, and N=A[5]^4. Use u=(5^(T−1),0), v=(0,1). The principal diagonal units a form a cyclic central subgroup C_(5^(T−1)) of P. Write B for the upper shear v↦v+u on each translation coordinate and C for the lower shear of A. Put z=[B,C] (choose either fixed sign); it is a generator of the order-five subgroup of the principal diagonal factor. Then
```
L = span(u₁,…,u₄),    D₀ = span(z),    [P,P]=L⊕D₀.
```
The normalizer of the principal shore has a tame diagonal complement (α,δ)∈(F₅^×)², implemented by Teichmüller units on the long coordinate and usual units on the short one. Its conjugation on L is the scalar α and it fixes z. Conjugation by P fixes all of V since P has class two; the other actual direct factors of G₃ centralize V. Consequently
```
D₀ = C_V(G₃),     L = [G₃,V].
```
The right sides are intrinsic in G₃. Both are therefore preserved by every element of the full ordinary Aut(G₃), not only automorphisms respecting a named coordinate chart. At T≥3 one can also recognize D₀ as the subgroup of order five in P⁵; at T=2 P has exponent five and this substitute disappears. The two-sided center-to-abelianization distinction in the [cross-deposit calculation](https://github.com/eliottcassidy2000/math/blob/202e369da1524d72597ccc702692735249b03ec9/research/cauchy-cross-clock-deposit-erases-top-central-digit-in-abelianization.md) is consistent with this split: precisely z is the central unit that is an actual mixed commutator.

## Every block-diagonal output motion occurs

A change of the four identical N columns by any M∈GL₄(F₅) commutes with Aut(A), so it extends to an automorphism of H with M on L and the identity on z. For each s∈F₅^× choose a unit lift modulo 5^(T−1). Inside Q=O₅(Aut A), fix B, send C to C^s and send the principal diagonal generator to its s-th power. These prescriptions respect the class-two presentation of Q: B,C have order five, the only nontrivial bracket is the named order-five power of that principal generator, and the principal generator is central. They are invertible, commute with tame diagonal conjugation (both B and C are tame eigenlines), and leave the action of Q on N unchanged, since that action reads only the B-coordinate. Thus this extends fixing N and the tame complement, acting on z by s and on L trivially. Both families extend by identity on the other direct factors of G₃. Conversely characteristicity of the summands bounds the action by this very product, proving exactness.

The inner action on V is the full scalar group on L and identity on D₀. Hence the outer group at rung three has a quotient PGL₄(F₅)×F₅^× detected on the outputs. This quotient is not a claim about the entire fourth group or its first complete rung. The intrinsic distinction is a fixed output versus four moving outputs, not merely the dimension-five central-product display.
