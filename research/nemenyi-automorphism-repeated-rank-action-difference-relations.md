# A relation test for repeated-rank automorphism lifts

In the [repeated-GL5 exhaustion](./automorphism-tower-envelope-restores-active-gl5-exhaustion.md), put (G=M_1), (j=j_1:Cto G), (B=j(C)), and (W=ker j). The equivariance of (j) makes (B) a binary (G)-module under conjugation. The [identity-fiber calculation](./euler-automorphism-tower-repeated-rank-kernel-maps.md) establishes (Wsubseteq D=[G,C]), that (G) acts trivially on (W), and that (dim W=2, dim(C/D)=m+1).

**Test.** For a proposed (etainoperatorname{Aut}(G)), first require (eta(B)=B). Choose generators (s_i) of (G), a basis (b_j) of (B), and any lifts (c_j,c'_j) of (b_j,eta(b_j)), respectively. Form two binary matrices with columns in (D):
[
  L_{ij}=(s_i-1)c_j,qquad L^eta_{ij}=(eta(s_i)-1)c'_j.
]
Then (eta) lifts in the normalized pair if and only if the two matrices have the same nullspace. It suffices to check (ker Lsubseteqker L^eta). In the repeated-rank family, every passing candidate has exactly (2^{2m+2}) lifts. In particular, its action on the two lines as a plane (W) is forced by its effect on relations, even if it acts trivially on some quotient data.

## Proof

All columns are independent of the choices of lifts: their differences are in the pointwise-fixed kernel (W). They span (D): for words in a generating set use ((gh-1)c=(g-1)hc+(h-1)c) and ((g^{-1}-1)c=-(g-1)g^{-1}c). The same argument applies to the twisted columns. A lift (d) necessarily sends every (L_{ij}) to (L^eta_{ij}).

Conversely, preservation of relations defines a linear map (e:Dto D) satisfying those assignments, which is invertible because the target columns span. Equivariance of (j) yields (je=eta j) on (D), so (e(W)=W). Since (Wsubseteq D), the quotient map identifies (C/D) with (B/j(D)). Choose a complement of (D) in (C); extend (e) by sending each complement basis element (v) to any lift of (eta j(v)). This extension is invertible because it is invertible both on (D) and on (C/D). It satisfies (jd=eta j). On the generator differences, (d(s_i-1)c=(eta(s_i)-1)dc) holds for every (c), since both sides depend only on (j(c)) and the basis checks hold by construction. Hence (d) has the required equivariance. Each complement basis image can be adjusted independently by (W), proving the count.

There is a short rejection certificate. Pick basis columns for (D) in (L), and express each nonbasis column in them. On first failure of a matching relation in (L^eta), the columns of that relation, at most (dim D+1), witness nonliftability. Separate rank checks do not suffice: take (G) elementary abelian on (b_1,b_2,s_1,s_2), let (C) have basis (c_1,c_2,w_1,w_2) with (j(c_i)=b_i) and (j(w_i)=0), and let (s_i-1) send only (c_i) to (w_i). The (b_i) act trivially. Swapping (s_1,s_2) but fixing (B) preserves all generator ranks and total rank, yet sends the zero test ((s_1-1)c_2) to (w_2), so it does not lift. Simultaneously swapping (b_1,b_2) passes, interchanging (w_1,w_2).

## Where there is a coherent lift

Let (A) be the subgroup of proposed automorphisms that pass, and choose a complement (U) to (j(D)) in (B). Over the stabilizer (A_U) the normalized extension splits: select a linear lift (t:Uto C) and use the decomposition (C=Doplus t(U)). For each (etain A_U) take the forced action on (D), and take (teta t^{-1}) on (t(U)). These choices compose, because the action on (D) is unique. Conjugation on the kernel (operatorname{Hom}(C/D,W)) is the action on (W) on the output and the inverse action on (C/D) on the input. No invariant complement for all of (A) is asserted.

This replaces a search over (operatorname{GL}(C)) by named action-difference relations for each fixed middle automorphism. It does not compute the full stabilizer (A) or establish any tower recurrence.
