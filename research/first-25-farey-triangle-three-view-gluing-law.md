# The three-view gluing law for rational-circle chords

The [two-endpoint first-25 comparison](./first-25-farey-perspectives-frobenius-prufer-carries.md) keeps a relative unit k instead of just the determinant. The next test is whether three independently possible determinant labels can be glued on the same rational triangle. This strengthens the named-ray distinction in the [Farey and Pythagorean atlas](./first-25-farey-norms-and-square-sum-marks.md). It concerns primitive rational columns, not the assertion that the bubbles in the attached picture are all determinant labels.

## Exact count

Prescribe positive integers a,b,c as the cyclic determinants det(v,w),det(w,u),det(u,v) of primitive columns. Signs on an ordered projective triple are chosen so the three determinants are positive when that orientation is possible; that choice is unique up to simultaneous reversal. Count ordered triples modulo SL₂(Z). For each prime p put the three valuations in sorted order s≤t≤z. The answer is the product of these local numbers:

| sorted valuations | local number |
|---|---:|
| s<t | 0 |
| s=t=0 | 1 |
| 0<s=t<z | φ(p^s) |
| 0<s=t=z | p^(s−1)(p−2) |

Thus the smallest valuation must occur at least twice at every prime. There is one further obstruction: three equal positive 2-adic valuations are forbidden. Both tests are homogeneous in the choice of ordered marked pair. Equal pairwise measurements alone do not ensure a three-site gluing.

## Proof: retain the relative unit until the third node is installed

Normalise u=(1,0), v=(k,c), with k a unit mod c. The linear relation a u+b v+c w=0 forces

    w=(-(a+bk)/c, -b).

It is a primitive integral column exactly when c divides a+bk and gcd((a+bk)/c,b)=1. This depends only on k mod c. The CRT then splits the count, but only after this *same* k has been used in both conditions.

For a prime p set α=v_p(a), β=v_p(b), γ=v_p(c). When γ=0, there is no variable and primitivity requires α=0 if β>0. When γ>0 and β=0, there is one solution for k mod p^γ; it is a unit exactly when α=0. When γ,β>0, the two conditions amount to v_p(a+bk)=γ. If α≠β this always equals min(α,β) for unit k, giving either all φ(p^γ) units or none. If α=β=A<γ, the required k lies in one unit class mod p^(γ−A) but not its unique lift mod p^(γ−A+1). This gives φ(p^A) choices mod p^γ. If α=β=A=γ, all except one of the nonzero residue classes mod p work, giving p^(γ−1)(p−2). Finally α=β>γ gives none. These cases are exactly the symmetric table.

## Consequences in the first 25

* Equal label **24** cannot glue a primitive triangle, although every determinant-24 chord exists and its four-view orbit test is well defined. Equal label **25** gives **15** ordered triangles modulo SL₂(Z), since its sole nontrivial factor contributes 5·(5−2). The jump is a three-site obstruction, not the separate analytic dilation 25/24.
* Equal labels **3 and 5** give **1 and 3** triangles respectively. Equal label 7 gives 5. This is an actual p−2 mechanism, coming from the deletion of one marked residue among the units; it is separate from the 3→5 planar/Platonic analogy or a claim about Moore graphs.
* The three labels {2,3,6}, {2,4,8}, and {3,5,15} each fail at a prime where the minimum valuation is unique. They can exist as three separate chords but not as the three determinants of one primitive triangle. In contrast (2,2,4) and (6,6,12) each have one class. Any pairwise coprime triple has exactly one class.

This is an exact rational-circle analogue of the prior tournament-gluing distinction: the shared middle mark is not recovered from orbit sizes, and an obstruction can first appear at a triangle even when every edge exists.
