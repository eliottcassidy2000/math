# Every complete nonabelian simple terminal has a decidable finite-seed basin

The [Mathieu splitting result](https://github.com/eliottcassidy2000/math/blob/a3a8185d7a209a758791c82aa2eb1f84590d469f/research/hardy-mathieu-terminal-no-nilpotent-entry.md) and the [trivial-terminal tree](https://github.com/eliottcassidy2000/math/blob/1e6cd62445a0eaa4aa4c7d9fe1c8e3622af48809/research/erdos-aut-trivial-terminal-full-predecessor-tree.md) extend to **every finite complete nonabelian simple terminal S**, whether or not its Schur multiplier is trivial. For a finite group G let U=Z∞(G) and L=γ∞(G) be its hypercenter and stable lower-central subgroup. The exact test is:
```
G reaches S  iff
  G/U ≅ S, and Aut(U fixing L∩U pointwise) reaches 1.
```
The latter basin is decidable by the cyclic totient-chain test. Thus a halting compiler whose only allowed accepting endpoints are drawn from a fixed finite list of complete nonabelian simple groups (and possibly the trivial group) is impossible. This does not bound unrestricted complete terminals.

## The possibly nonsplit central product still gives a split first successor

If G/U≅S, the [stable lower-central splitting lemma](https://github.com/eliottcassidy2000/math/blob/4b7b9ae3f12b4fd58bbe4f7499dd2ba748278b3f/research/euclid-aut-saturated-perfect-hypercentral-quotient-splits.md) gives G=LU, [L,U]=1, L perfect, and Z(L)=L∩U=D. This is a central product: it need not have a complement to D. Both L and U are characteristic.

An automorphism of G induces an inner automorphism of S since S is complete. The inner action lifts using L; the image of L in Inn(G) is isomorphic to S since its kernel is exactly D. Remove this action. An automorphism now inducing identity on S restricts to identity on L, because the discrepancy on L is a homomorphism L→D and L is perfect. It restricts to an automorphism of U fixing D. Conversely any such automorphism of U extends uniquely by fixing L: agreement on D gives the well-defined action on the central product. This kernel centralizes the lifted inner image of L (it fixes L pointwise). Hence
```
Aut(G) ≅ S × Aut(U fixing D pointwise).
```
The actual full Aut operation therefore separates the possibly glued tail in one step.

## There is no entry from a nilpotent rung

If G is nonnilpotent and reaches S, the composite conjugation image is subnormal in S. It cannot be trivial, since the kernel of an n-step composite lies in Z_n(G), by induction on the commutator definition of the upper central series. Thus the image is S. The hypercenter maps to a nilpotent normal subgroup of S, so is killed; the kernel is exactly U.

Suppose now a nilpotent P were followed by the first nonnilpotent group G=Aut(P) of a tower reaching S. We just proved G/U≅S. The normal nilpotent subgroup Inn(P) maps trivially to S, so it lies in U. Then L commutes with Inn(P), hence is normal inside the group of central automorphisms of P. Since L has the simple composition factor S, so does that central automorphism group. By the [adjoint-ring proof in the Mathieu note](https://github.com/eliottcassidy2000/math/blob/a3a8185d7a209a758791c82aa2eb1f84590d469f/research/hardy-mathieu-terminal-no-nilpotent-entry.md), its nonabelian simple composition factors can only be projective special linear groups.

No nonabelian simple PSL group is complete. For dimension at least three, inverse transpose is outer: if it were projectively conjugation, unipotent eigenvalues force any scalar ambiguity on elementary transvections to be 1. The conjugator would then send the image line of E_ij(1)−I to that of E_ji(−1)−I, mapping the fixed line ⟨e_i⟩ to ⟨e_j⟩ for each j≠i, impossible. In dimension two over an odd field, conjugation by a matrix of nonsquare determinant is outer by the same scalar argument: a projective centralizer of the elementary transvections is scalar. In dimension two over an even field of size at least four, a nontrivial Frobenius is outer: it fixes E_12(1) and E_21(1), forcing any projective conjugator to be scalar, yet moves E_12(a) for some a. The small nonsimple cases are irrelevant. This contradicts completeness of S, so a nilpotent rung cannot precede S.

## Decision and a restriction on reverse rays

If the split S×B reaches S, the product persists while B is solvable, since S is the stable derived subgroup and B its characteristic centralizer. In fact B must be nilpotent: equivalently by the preceding structure theorem its hypercentral quotient must be trivial, since (S×B)/Z∞(S×B)≅S whenever S×B reaches S. Thus B is characteristic at all the relevant rungs and reaches 1. Conversely if B reaches 1, all its rungs are cyclic by the trivial-terminal theorem, so the product decouples and reaches S. This proves both directions and supplies an algorithm on explicit finite tables.

A proper directly indecomposable precursor may still be a glued first rung when S has a nontrivial multiplier. It cannot be the successor of another precursor, since every successor splits and the second factor would have to be nontrivial for a proper precursor. Thus a reverse ray at a complete simple endpoint can have coupled leaves, but **no coupled infinite tail**.

## Complete direct products of simple terminals

The same exact criterion holds if S is a direct product of **pairwise nonisomorphic complete nonabelian simple groups**. Such an S is complete, and the central-product calculation applies unchanged because S is perfect. To show every predecessor has hypercentral quotient S, compose the canonical maps to the terminal. If some image is deficient, take a transition F→G=Aut(F) where that image first becomes all of S. Then G/Z∞(G)=S, by the kernel and nilpotent-image arguments above. The image I of F in G is normal, and its projection to S omits some simple factor S_i (normal subgroups of a direct product of nonabelian simple groups are products of factors).

Let G_i be the preimage of the factor S_i in G. Its hypercenter is Z∞(G), since that subgroup is hypercentral already in G and the quotient S_i is centerless. Apply the lower-central lemma to G_i: its stable lower-central subgroup L_i is perfect, centralizes Z∞(G), maps onto S_i, and is normal in G. Because the projections of I and L_i commute in S, [I,L_i] lies in L_i∩Z∞(G), hence in Z(L_i). Each element of I therefore acts as a central automorphism on perfect L_i, which is necessarily the identity. Thus L_i lies normally in the central automorphism group of F. Its factor S_i cannot occur there, as above. Contradiction. This proves the claimed exact test and decidability also for a fixed finite menu built from these complete semisimple endpoints.

A concrete nontrivially glued leaf in the single-factor case is Co₀→Co₁: the [ATLAS entry](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/Co1) gives complete Co₁ and its perfect double cover Co₀. Here U=D=C₂ and the pointwise-fixing automorphism group is trivial. Co₀ is directly indecomposable (it is perfect with simple quotient by its center), but the criterion forbids any predecessor of that coupled leaf. This contrasts with the multiplier-free Mathieu basin without letting a finite-table compiler in.
