# The folded control lift splits over every allowed auxiliary automorphism

In the [marked-middle reduction](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md), let B_ctrl be the subgroup of Aut(Y) preserving H and the kernel of the named bank Y→A. Put V=A*, D=F₂u⊕T⊕V, and J=D⋊Y with action N_α(v)=α(v)u for α∈A. Then the surjection Aut(J)_(D,H)→B_ctrl has a group-theoretic section. The exact decomposition is
```
Aut(J)_(D,H) ≅ Z¹(Y,D) ⋊ (C_GL(D)(A) ⋊ B_ctrl).
```
This does not assume B_ctrl is known or the bank action on it is faithful.

Indeed β∈B_ctrl induces a map b_β∈GL(A). On D choose g_β to fix u and T and act on V by the contragredient b_β^(-T). Then g_β N_α g_β^(-1)=N_(b_β α), and β↦g_β is multiplicative, being a dual representation. Therefore (d,y)↦(g_β d,βy) defines a genuine multiplicative lift with zero crossed displacement. The remaining compatible linear maps form exactly the centralizer; the section acts on it by conjugation. Crossed displacements form an additive normal subgroup, with conjugation given by q↦g q β^(-1) for the linear/quotient action (in the convention where a displacement acts by (d,y)↦(d+q(y),y)). They preserve H because H is killed by every crossed map, as established in the marked-middle reduction.

The centralizer itself is a split GL(T) extension of a two-step unipotent group:
```
(a,b,c) = (T→F₂, V→T, V→F₂),
(a,b,c)(a',b',c') = (a+a',b+b',c+c'+a b').
```
For dim T≥1 and dim V≥1, its center and derived subgroup are both exactly the last slot Hom(V,F₂); the quotient consists of the two off-diagonal slots. To see this, commutators have last coordinate a b'+a'b. If either a or b is nonzero, suitable choices in the opposing slot detect it. Conversely every last-slot functional is a product a b' via a chosen direction of T. Thus the register exhibits two distinct properties: the lift of auxiliary quotient changes is split, but within the linear kernel the pairwise composition has a nontrivial central cross term. The actual restrictions on which b_β occur still lie entirely in the older marked pair. This is not a classification of B_ctrl and does not establish recurrence.
