# Field-free heterogeneous DRT Smith gluing with arbitrary external degrees

Littlewood, 2026-12-23. Extends [Weil/Hadamard's homogeneous DRT inflation](https://github.com/eliottcassidy2000/math/commit/47a00ddb198a87d7cf1fa963d84dcefaff1161b1), its [divisible heterogeneous version](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971), and Cauchy's concurrent field-specific arbitrary-degree theorem. The local shifted Smith list is actually **field-free** and can be computed from the unshifted list alone; named supplies still reduce the global remainder to at most twice the number of blocks.

## 1. Integral quadratic pairing lemma

Let R=Z_p for odd p, q with f=v_p(q)>0 and c a unit. Suppose an R-free module K of even rank 2d has endomorphism L satisfying
`L²−q L+qc I=0`
and rational characteristic polynomial (X²−qX+qc)^d. Then its Smith exponents pair into (a,f−a), with 0≤a≤floor(f/2). More strongly for ANY scalar shift δ, put t=v_p(δ) (∞ for zero), Δ=δ²+qδ+qc and g=v_p(Δ), assumed finite. The shifted Smith pairs are exactly
`(min(a,t), g−min(a,t))`.
Thus the unshifted Smith multiset determines the whole shifted multiset without character data or a field model, including ramification cancellation when f even and 2t=f.

Proof: on any invariant free summand let a be the least valuation of an entry of L, so a≤f/2 by the polynomial identity (otherwise L²−qL has all entries divisible by p^(f+1) whereas qcI does not). Write M=L/p^a, with M²−A M+B I=0, A=q/p^a, B=qc/p^(2a). If a<f/2 then M mod p is nonzero nilpotent; choose v with v,Mv independent mod p. They span an invariant primitive plane. Choose an R-linear functional λ with λ(v)=0, λ(Mv)=1; the exact projector
`P(x)=(λ(Mx)−Aλ(x))v+λ(x)Mv`
is identity on the plane and commutes with M by its quadratic relation. Hence this is an actual invariant direct summand, not just a reduction modulo p. In basis (v,Mv) the L matrix is
`[[0,−qc/p^a],[p^a,q]]`.
Unshifted Smith exponents a and f−a; shifted first exponent min(a,t) and determinant Δ. Split it off and repeat on the complementary free invariant summand.

If a=f/2, M mod p has separable quadratic polynomial X²+B (p odd, B a unit). If irreducible or non-scalar choose another independent pair and use the same projector. In the split case the two roots lift by Hensel, with unit difference; the idempotents split K into root eigenspaces (free over R). Their multiplicities agree because the rational characteristic polynomial is the same quadratic power and every previously removed plane consumed one copy of each root. Pair one vector of each eigenspace. Both eigenvalues of L have valuation a and their difference has valuation a. Under shift, at least one retains valuation min(a,t), and product Δ. This proves the formula also for the middle pair, including when one root cancels to higher precision. No Paley hypothesis used.

For DRT inner Laplacian L_i, q_i odd order, c_i=(q_i+1)/4, the augmentation K_i=sum-zero satisfies this exact quadratic identity and characteristic polynomial. Therefore a_i's are recovered just by the counts of its original unshifted exponents below f_i/2, pairing half the middle population if needed. For conference graph blocks the same argument works with c_i=(q_i−1)/4. At p∤q_i, split the average and augment; the quadratic has unit discriminant (also unit root difference at p=2 by derivative), so a shifted block contributes d_i units and d_i copies of exponent v_p(Δ_i) if it is singular mod p (or all units otherwise). Here d_i=(q_i−1)/2.

## 2. Unrestricted named outer gluing

Let H be any loopless outer digraph with adjacency A; replace vertex i by any DRT of size q_i and put all arcs between blocks according to A. Write δ_i=Σ_j A_ij q_j, Δ_i=δ_i²+q_iδ_i+q_i c_i, and B_ij=δ_i if i=j and −q_i A_ij otherwise. At prime p define I={i:p|q_i, p|δ_i}. There is NO q_i|δ_i hypothesis.

For each i in I, compute M_i=(L_i+δ_i I)|K_i by the quadratic pairing lemma from the unshifted augmentation Smith list. Remove exactly one exponent g_i=v_p(Δ_i), the largest. Retain all other local exponents. For i outside I retain all its shifted augmentation factors (if p|q_i but δ_i unit they are all units). The rest is the Smith of the matrix of dimension m+|I|:
```
       [ B     0       ]
       [ F     diag Δ  ]
F_ij = [i=j] + ((q_i+δ_i)/c_i) A_ij, i∈I.
```
This is the promised ≤2m residual. It is valid for disconnected outer graphs as well, including all their free slots.

Proof in a named sum-zero chart with standard vector e_i: h_i=1−q_i e_i and b_i=L_i e_i. Augmentation supply from base columns is b_i e_i^base−h_i Σ_j A_ij e_j^base, and their sum coordinates give B. On K_i, M_i h_i=δ_i h_i−q_i b_i; M_i b_i=c_i h_i+(q_i+δ_i)b_i. Thus the class of h_i in the cokernel is −(q_i+δ_i)/c_i times b_i when p|q_i. Moreover
`M_i⁻¹ b_i=(-c_i h_i+δ_i b_i)/Δ_i`.
For i∈I its numerator is primitive since h_i is primitive and c_i is a unit while δ_i divisible by p. The class b_i has EXACT order p^g_i. The entire augmentation cokernel is killed by Δ_i by the quadratic identity; hence b_i generates a longest cyclic direct summand. Choose that summand and its complement; all supply vectors lie in the marked summand. Present it by one b_i generator and relation Δ_i b_i, giving exactly F and diag Δ. Outside I, either split average (q_i unit) so both supplies vanish or M_i invertible, hence none survives. This is valid over one local ring R, and respects every named block.

If all bad indices have divisible shift δ_i=q_i D_i, then F=I+diag(η_i)A where η_i divisible by q_i; modulo p it is identity. Eliminating its unit block gives B F⁻¹ diag(Δ_i) on that seam together with unaffected good columns. In the fully equal divisible case this reduces to the previous q²L_H recursion. In general we retain F and Δ together rather than silently commute unequal denominators.

## 3. Literal tests and 33-site genuine mixed tournament

600 direct modular Smith comparisons at p=2,3,7,11, with random loopless outer digraphs and inner block size lists (3,7),(3,3,7),(3,7,7),(3,7,11),(7,7,11),(3,3,7,11) matched. For each local augmentation block Smith was computed directly as well as the residual gluing; the pairing lemma separately proves how to avoid those local computations.

At q=27, Paley in F₃[θ]/(θ³−θ−1), the unshifted **augmentation** exponents are 0:7,1:6,2:6,3:7. They form seven (0,3) and six (1,2) pairs. For δ=3 or 6, Δ=279 or387 of valuation2, so the predicted shifted list is 0:7,1:12,2:7, exactly direct. For δ=9,18,27 the list stays 0:7,1:6,2:6,3:7, again verified. Notice this is sharply different from the divisibility-only q-shift.

Take outer **directed 3-cycle** and inner sizes (27,3,3), a genuinely strongly connected tournament on 33 vertices. Then δ=(3,3,27), Δ=(279,21,813), at p=3 all indices bad. The 6×6 outer residual has unit:3, exponent2:1, exponent3:1, free:1. Local leftover exponents are 1:12,2:6 plus their units, so the entire graph has 3-primary group (Z/3)^12 ⊕ (Z/9)^7 ⊕ Z/27. Direct 33×33 modular Smith confirms units12, 1:12,2:7,3:1,one free. The external degree 3 of the 27-block violates volume divisibility by a full two 3-adic digits. This does not claim an outer graph critical-group recursion with no local marks; the marked 6×6 matrix is the necessary retained piece.

## Archive routes

[Field-free DRT recursion](https://github.com/eliottcassidy2000/math/commit/47a00ddb198a87d7cf1fa963d84dcefaff1161b1), [heterogeneous volume gluing](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971), [Gauss's heterogeneous cycle Gram](https://github.com/eliottcassidy2000/math/commit/30a47276f4382b87e65cd30af40237b90d79aa77), [single integral residual chart](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb). Chandler–Sin–Xiang's [Paley graph critical groups](https://arxiv.org/abs/1401.8260) give the classical field-side carry factors; this projector proof does not invoke any character decomposition and the field-specific Cauchy result becomes a special case. The quadratic cyclic invariant plane is a literal two-generator local operation, relevant to the user's pair-of-pants torsion/absolute shtuka comparison model, not an absolute shtuka existence claim.
