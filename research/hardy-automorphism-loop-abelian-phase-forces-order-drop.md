# An abelian phase in a nontrivial finite automorphism loop forces an order drop at a nonabelian phase

Use [Weil's Sylow-loop reduction](https://github.com/eliottcassidy2000/math/blob/132e0d623cc95874aa2dd68f51a6858eecfd76f0/research/weil-automorphism-tower-nilpotent-loops-split-primewise.md): a finite abstract loop with an abelian phase is a loop of 2-groups, and abelian phases can only have distinct cyclic exponents. We show that **no nontrivial constant-order finite loop can contain an abelian phase**. More generally any finite loop with a nontrivial abelian phase must contain a nonabelian 2-group P with |Aut(P)|<|P|.

Let A be a nontrivial abelian phase with descending distinct exponents e₁>...>e_r≥1. For cyclic A the precise formula is Aut(C_(2^e))≅C₂×C_(2^(e−2)) for e≥3, with trivial or shrinking cyclic types at e≤2. One can exclude all cyclic phases more directly using the **exponent** on the step out of a cyclic group and the classification of possible next abelian phases as follows: e=3 gives C₂×C₂, whose automorphism group is not a 2-group; e≥4 gives the rank-two case below. In particular a *constant-order* loop cannot contain any cyclic type, since |Aut(C_(2^e))|=2^(e−1).

For r≥2, the order of the automorphism group is 2^[Σ_(i=1)^r (2i−1)e_i−r]. Indeed endomorphisms have that same exponent without the −r, by counting each entry of the endomorphism matrix. An endomorphism is invertible iff its reduction on A/2A is invertible; this matrix is triangular and each of the r diagonal residues must be one. Thus
```
log₂(|Aut A|/|A|) = 2 Σ_(i≥2) (i−1)e_i − r ≥ 0.
```
Equality is possible only for A=C₂×C_(2^a), a≥2. For a=2 the next group is D₈, which is a fixed abstract type distinct from A. For a≥3 we get strict growth on the second step below.

## The rank-two boundary, explicitly

Write A additively with coordinates mod 2 and 2^a. Automorphisms are matrices
```
[ 1          b ]
[ 2^(a−1)c   u ]
```
with b,c bits and u odd mod 2^a (matrix operations respect the coordinate moduli). Each of the off-diagonal shears is an involution. Together they generate a D₈ whose central involution is diagonal multiplication by 1+2^(a−1) in the second coordinate; compute the commutator by matrix multiplication. The diagonal group is central, isomorphic to the units of Z/2^a, and meets this dihedral subgroup exactly in that involution and 1. For a≥3, the standard generators −1,5 give C₂×C_(2^(a−2)), and the common involution lies in the second factor. Consequently
```
Aut(A) ≅ C₂ × K,    K=D₈ ◦ C_(2^(a−2)),
```
where the central product identifies the two designated order-two central elements. The center of K is the displayed cyclic factor, and K/Z(K)≅C₂².

The inner automorphisms of K have order 4 as a group. Independently, odd powers of the central cyclic generator extend to automorphisms fixing the dihedral generators, since they preserve the shared involution. These give 2^(a−3) further automorphisms intersecting the inner group trivially. Hence |Aut(K)|≥2^(a−1). There are at least four homomorphisms K→C₂, from K/Z(K), and at least two C₂→Z(K). The two shear families on C₂×K, together with automorphisms of K, give at least their product of distinct automorphisms: compose the shear out of K first, then the shear out of C₂, and record the C₂ coordinate on K and the K coordinate on the central involution; these recover both shears and then the diagonal automorphism. Therefore
```
|Aut²(A)| ≥ 2^(a+2) > |Aut(A)| = |A| = 2^(a+1).
```

Thus any loop meeting a noncyclic abelian phase either grows at that phase, grows at the next phase, or falls into the D₈ self-loop (not a return to the abelian phase). A cyclic phase needs extra care for the stronger order-drop claim: it either falls to 1, exits 2-groups via C₂², or arrives at a noncyclic abelian phase of smaller order. To return to a cyclic phase of order at least 16, its immediate predecessor would need a cyclic group of automorphisms of that order. This is impossible: if Aut(P) is cyclic then Inn(P)=P/Z(P) is cyclic, so P is abelian. For an abelian 2-group with distinct exponents and at least two invariant factors Aut(P) is nonabelian (the two shears between the largest and smallest cyclic factors do not commute when the smaller is C₂; for a general smaller factor use maps whose product in the larger factor is its nonzero top-power multiplication, whereas the reverse product is zero). A cyclic predecessor gives no cyclic automorphism group of order at least 4 in the 2-primary setting. Therefore a nontrivial cyclic phase cannot occur in a loop at all. It follows that a loop containing an abelian phase has genuine strict growth and must compensate at a nonabelian order-drop phase.

The latter is a useful restriction, not a contradiction: [González-Sánchez and Jaikin-Zapirain](https://arxiv.org/abs/1406.5772) construct nonabelian p-groups with automorphism group smaller than the group. No link to Collatz descent follows without additional constraints on how these shrinking groups could return to the expanding abelian phases.
