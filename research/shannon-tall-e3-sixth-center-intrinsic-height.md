# Intrinsic sixth-center height on the taller e=3 branch

Combine the [sixth Heisenberg seam](shannon-tall-e3-sixth-heisenberg-seam.md) with the [canonical center/abelianization receipt](automorphism-tower-center-abelianization-diagram-sharp-canonical-receipt.md). For e=3,p≥5,T≥7, let a=T−2, write G5=C_p×B as above, and put A=(B_ab)_p, Z=Z(B), i:Z→A. We have
```
A = C_(p²)^2 × C_p^4 × C_(p^(a−2)),
Z = C_(p^(a−2)) × C_p².
```
The two short Z directions map to zero; the long direction maps to p times the long A direction with compatible generators. In particular ker i is elementary, and p²A⊂i(Z) even without choosing an intrinsic complement.

For x∈A define h(x)=p z for any z∈Z satisfying i(z)=p² x. This is well defined since p ker i=0, additive, and equivariant for every automorphism of B (definition uses only characteristic maps). On Z it satisfies h i=p³ id, and its image has order p^(a−4). In coordinates h on a generator of the long A rail is p² times the generator of the long Z rail; all short source rails die. Extend it by zero on the prime-to-p abelianization.

The central correction β(b)=b h([b]) is an automorphism: it is identity modulo Z and acts on Z by the unit 1+p³. By equivariance it belongs to Z(Aut B), and fixes Z[p] pointwise. The split-center lemma therefore makes (1,β) a genuine central element in the full ordinary sixth rung, not just an element central in a chosen shear normalizer.

Its order is exactly p^(a−4)=p^(T−6): β^k(b)=b h([b])^S_k where S_k is the sum of the first k powers of 1+p³. For k=p^j, v_p(S_k)=j, by the binomial valuation formula. A b with maximal h-image reads this order. Thus
```
C_(p^(T−6)) ≤ Z(Aut^6 G),      T≥7, e=3, p≥5.
```
In particular first centerlessness cannot occur at six on these tall heights, and the nonzero center can be arbitrarily large. This is a lower bound, not an exact center or a general first-complete-rung theorem. T=5,6 still need a distinct test.

The transfer uses the same guarded radix principle as the [old f/g tetrahedron](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md): two divisions are paid before reading one reverse digit. The [four-corner move-square](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) requires the true composite center map h i rather than the two isolated lengths; the [Petersen voltage comparison](../05-knowledge/results/petersen_golden_seams_20261203/TRANSPORT.md) similarly retains the mixed translation on return.