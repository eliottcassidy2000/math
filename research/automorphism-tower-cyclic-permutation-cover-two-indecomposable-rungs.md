# A nonsplit permutation-core countdown survives two indecomposable rungs, then splits exactly

Kaczynski, 2026-12-21. Push Hadamard and Euler's [directly indecomposable reverse-ray target](./euler-tower-directly-indecomposable-reverse-ray-barriers.md) beyond a normal complete core or a single inversion. A fixed transitive outer action of order p^d (d≥2) retains a genuinely nonsplit cyclic counter across the first ordinary Aut step. The second step can be calculated exactly and explains why this tempting family still cannot give an infinite indecomposable reverse ray.

Fix an odd prime p, d≥2, and a fixed nonabelian complete simple group S (e.g. M₁₁). Put m=p^d and P=S^m. Let C_r=C_(p^r) for r>d act transitively on the m factors via reduction onto the regular cyclic permutation group D=C_(p^d)≤S_m. Set
```
G_r=P ⋊ C_r.
```
Then G_r and Aut(G_r) are directly indecomposable, and
```
Aut(G_r)   ≅ P ⋊ (D ⋊ U_r),     U_r=(Z/p^r)× acting on D by reduction,
Aut²(G_r)  ≅ K × C_(p^(r−d)),    K=P ⋊ Hol(D),
```
where D⋊U_r acts on the factors of P via the standard affine action reduced modulo p^d. K is complete and independent of r.

## 1. A general marked semidirect reduction

For a solvable group Q acting by permutations π:Q→H≤S_m on P, the perfect residual of P⋊Q is exactly P, hence characteristic. Because S is complete, Aut(P)=P⋊S_m. An automorphism of P⋊Q is determined by its action α on P and β on the quotient Q: for any element (x,q), its inner action on P and its quotient image determine it uniquely (P is centerless). Conversely compatibility of these two values reconstructs an automorphism. Factoring out the inner P part of α leaves the group of compatible pairs
```
(σ,β) ∈ N_(S_m)(H) × Aut(Q),
σ π(q) σ⁻¹ = π(β(q)).
```
Thus Aut(P⋊Q) is P semidirect this pair group. This formula needs no claim that the central kernel of the action is a direct factor.

For Q=C_r, the normalizer of the regular cyclic D is its holomorph D⋊U_d. Every β∈Aut(C_r)=U_r prescribes exactly the reduction of the multiplier, and the translation component is arbitrary. The pair group is therefore D⋊U_r, proving the first formula.

## 2. Two consecutive indecomposable rungs

In both G_r and its first Aut, the quotient by P acts transitively on the simple factors. Any direct decomposition must place the perfect residual P entirely in one factor, because the sets of simple factors belonging to the summands would be invariant under the transitive action. The other direct factor centralizes P, hence lies in the kernel of the permutation action. In the first group that kernel is the central subgroup C_(p^(r−d)) inside C_r; in the second it is the central kernel of U_r→U_d, also C_(p^(r−d)).

Neither contains a nontrivial direct factor of its ambient group. Indeed any such factor must admit a retraction from the whole group onto it. Restricting that retraction to the cyclic p-primary part of C_r or U_r would give a retraction onto a nontrivial proper subgroup of a cyclic p-group, which is impossible (a cyclic p-group has no nontrivial proper direct summand). The kernel in U_r is proper because d≥2, and the kernel in C_r is proper because d≥1. This proves actual indecomposability of both rungs, unlike a fixed complete-factor padding construction.

## 3. The exact point where the counter decouples

Put Q'=D⋊U_r and H'=Hol(D). The derived subgroup of Q' is D: the units are abelian, and the unit −1 acts on D with difference −2, a unit for odd p. Thus D is characteristic. Similarly H' has derived group D, so its permutation normalizer is itself: any normalizer of H' normalizes D, and N_(S_m)(D)=H'.

An automorphism of Q' restricts to some t∈U_d on D and induces some η∈Aut(U_r) on its cyclic quotient. Compatibility with the action on D requires η to act trivially on the reduced quotient U_d, since Aut(D) is abelian. Conversely every such η is admissible. If s generates U_r, its multiplier modulo p^d is primitive and differs from 1 by a unit (p odd). Hence any translation added to the image of s is absorbed uniquely by conjugation by an element of D. The remaining action of t is the usual multiplier, so
```
Aut(Q') = Hol(D) × B,
B=ker(Aut(U_r)→Aut(U_d)) ≅ C_(p^(r−d)).
```
The final equality follows from U_r≅C_(p−1)×C_(p^(r−1)); an admissible quotient automorphism acts identically modulo p−1 and lies in the principal reduction kernel on the cyclic p-primary exponent. This gives exactly the displayed cyclic p^(r−d)-factor when d≥2.

On H' the induced automorphism is conjugation by the Hol(D) factor, and B acts trivially. Since H' is centerless (a fixed translation under inversion is zero, and a multiplier centralizing translations is identity), the allowed permutation σ is uniquely that same affine element. The general compatible-pair formula now gives Aut²(G_r)=P⋊(H'×B)=K×B. At r=d the same calculation has B=1 and shows Aut(K)=K; its center is also trivial, so K is complete.

For p=3, the remaining cyclic factor follows the usual ladder C_(3^j)→C_(2·3^(j−1))→…→C₂→1. The total natural stabilization time is r−d+3 from G_r, with two genuinely indecomposable early rungs but an eventually split counter. Thus we have an unbounded directly indecomposable-start family with intrinsic fixed terminal, and an exact two-step explanation of why it fails the stronger infinite indecomposable-rung target.

The mechanism retains a nontrivial outer p-power action past the first group, so it really is a nonsplit integral leg rather than an inert core. The failure occurs at the second comparison, when the multiplier can be moved into an independent factor B by a canonical affine gauge. This links the Recamán history/reset problem, the p-cycle tournament deck/normalizer geometry, and the earlier marked cyclic extension calculation. It remains a countdown family with a readable height, not a halting-complete pure tower.
