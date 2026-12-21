# A halting-complete marked group tower: the missing operation is a nonsplit cyclic leg

Kaczynski, 2026-12-21. Respond to the request for substantive variations on the halting-to-automorphism-tower conjecture (the [divergent finite-group tower manuscript](https://github.com/kr1staps237/Automorphism-Towers) supplies the original setting). The following variant is exactly universal and isolates a particular obstacle in the unmodified conjecture. It is not a proof that the ordinary iteration G↦Aut(G) is universal.

## 1. Two intrinsic group operations with opposite arithmetic directions

Fix an odd prime p. Represent a nonnegative register r by C_(p^(r+1)), retaining its nontrivial root C_p at zero. The following group-type operations are intrinsic:
```
D_p(C_(p^(r+1))) = O_p(Aut(C_(p^(r+1))))       for r>0,
E_p(C_(p^(r+1))) = the cyclic nonsplit order-p central extension.
```
The first is C_(p^r): for a cyclic odd-prime-power group its automorphism group is cyclic of order (p−1)p^r. The second is C_(p^(r+2)), the cyclic central extension with quotient C_(p^(r+1)) and kernel C_p. The zero test is simply |G|=p. In other words these implement a decrement, increment, and zero test with no numerical counter decoding beyond the group type. The second operation is a canonical isomorphism class of extension; it is not a claim that ordinary Aut performs an increment. Its split counterpart C_(p^(r+1))×C_p does not increase the exponent and therefore cannot be substituted.

## 2. An autonomous finite-alphabet mixed tower is halting-complete

Fix a universal deterministic two-counter Minsky machine U, and choose four distinct odd primes p,q,s,t. Encode its finite control state i, two counters r₁,r₂, and live clock j into one finite abelian group with intrinsic primary factors
```
G(i,r₁,r₂,j)=C_(s^(i+1)) × C_(p^(r₁+1)) × C_(q^(r₂+1)) × C_(t^(j+1)).
```
The machine U is fixed once and for all, with its finite transition table built into a single state-independent group-type rule. For an increment instruction use E_p or E_q; for a conditional decrement use the corresponding zero test and D_p or D_q on the nonzero branch. Change the finite control factor by the appropriate bounded number of extensions or cyclic quotients; because U is fixed, that is a finite table of local instructions. On each nonhalt step use E_t on the clock, and at a halt leave the group unchanged. All other primary factors are left in place.

This creates one fixed computable transformation F on isomorphism classes of the encoded finite groups, using only primary-factor selection, automorphism, cyclic nonsplit extension, cyclic quotient, and equality to a named prime order. For any input machine M, use the standard computable universal two-counter encoding of M and its input to choose the initial group G(M) at clock zero. Then
```
F^j(G(M)) eventually stabilizes iff M halts.
```
Proof: induction gives exact counter-machine configurations until halt. The clock strictly increases on every live step, so no nonhalt step can even preserve the isomorphism type; nor can its orbit enter a finite cycle. At halt F is identity. This is a fixed finite-alphabet mixed automorphism/extension tower, not an external algorithm that first decides halting to choose a group. The live clock ensures that stabilization and boundedness are equivalent in this family.

## 3. A sharp restriction on this cyclic-register model

If the nonsplit extension operation is removed, and one permits only the primary part of Aut, quotients, and direct product with a fixed finite list of cyclic padding factors followed by retention of a cyclic factor of maximal exponent, each primary exponent stays below the maximum of its initial exponent and the padding maxima. Decrements and quotients lower it; split padding never raises that maximum. With finitely many control labels and fixed primes there are then only finitely many states reachable from each input, with an effective bound. Stabilization is decidable by finite orbit detection. Thus in this precise cyclic-register model, split padding plus automorphisms cannot replace the integral extension leg. To turn the proven variant into the original ordinary tower conjecture, an intrinsic *genuine successor group* whose automorphism group implements the needed increment/control is the missing step.

This is not a no-go for arbitrary finite group's ordinary automorphism tower: the known divergent examples are far richer and preserve central and outer action data outside this cyclic register class.

## 4. Recamán history and the tournament dictionary

Recamán's recursion chooses a subtraction a−n only when positive and not previously visited; otherwise it adds n. In the group register model its current a and step n have the D/E realizations above. Its finite visited set S is faithfully represented by the additional squarefree cyclic factor ∏_(k∈S) C_(ℓ_k), where ℓ_k is the kth prime in a reserved prime sequence. Testing whether k has appeared is exactly testing whether its named prime-primary factor exists; appending a new mark is direct product with that prime factor. A subtraction branch needs the same marked history, not merely the current counter. This is a finite-prefix realization of the Recamán recursion, not a claim about its coverage or growth. For halting universality the fixed two-counter machine is sufficient; the Recamán example explains the separate persistent memory register.

The finite transition table can itself be encoded as two tournament tilings: take an out-vertex for each state/branch, an in-vertex for each target state, and orient the cross edge from out to in exactly for the specified transition. Orient within each shore transitive, retaining named state/branch labels. For a zero-test branch there are two named out-vertices, so parallel transitions do not lose a bit. The cross block is precisely the old binary matrix/two-tiling dictionary. It captures the entire finite control relation at once; the group-primary zero test selects which directed edge is actually legal. Thus the tournament is the fixed relation, the cyclic group is the current discrete state, and the nonsplit extension is the extra integral step that the Boolean relation does not by itself implement.

## 5. Rigorous variants to pursue

* Universal mixed tower (proved above): automorphism-decrement plus canonical nonsplit extension-increment; autonomous group-type rule and exact halting/stabilization equivalence.
* Internalize only the increment: find a family of marked finite groups H_r and a fixed operation using Aut(H_r) whose persistent comparison factor is H_(r+1), with a separate quotient access to H_(r−1). This is narrower than constructing a universal pure tower and is the direct mathematical gap exposed by the mixed model.
* Pure tower with an observable rather than isomorphism stabilization: seek a marked invariant whose sequence reaches an absorbing value iff the computation halts, while unmarked groups can continue growing as padding. This weakens the original conjecture and would let a divergent carrier supply clock growth without demanding its whole group stop. A compiler still has to be built; no such universal observable is asserted here.

The construction combines the old Recamán visited-history split, the tournament binary matrix relation, and the marked integral extension/gluing problem in one precise halting-complete variation. It gives a testable bridge toward the original conjecture, rather than treating a finite graph encoding or a growing ordinary tower as a proof of universality.
