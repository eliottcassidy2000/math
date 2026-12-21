# Both remaining reverse-translation characters survive

Kaczynski, 2026-12-21. Continue the [two-character cutoff](./automorphism-tower-reverse-translation-cocycles-two-character-cutoff.md) and [split test](./euler-automorphism-tower-reverse-shear-exact-split-test.md). For m>=2 the restriction image has dimension exactly two, not merely at most two. The two tests are realized by explicit equivariant receipts on the normalized middle group. We use the same fresh-rank condition and the full normal forms from the [middle reduction](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md).

Notation: H=H_tw, A=Aut(H), Z=W⊕T with W=<u,z>, A0=ker(A→GL(Z)), P the full center-action quotient, C=H^1(H,F2)^A. We write the elementary center additively except inside group formulas. The relevant normalized middle group is X×J, J=D⋊Y, with automorphisms
```
eta(x,j) = (sigma(x) z^mu(j), lambda(x) tau(j)).
tau(d,y) = (g d + q(y), beta(y)).
```
Here q is measured on the original y, using the usual beta-conjugated crossed-map convention (equivalently adjust q by beta); beta is inner and preserves the bank, so rho(beta(y))=rho(y). In A0 the restriction of g to K_D=<u>⊕T is identity, and mu|K_D=0. The X normalizer preserves the middle simple-root character a* and swaps the other two. Let x_a be the middle simple-root generator of UT4(2), and let y_0 be the newest p_new in Y. Its outer bank coordinate is zero and its binary base-class label is the named p_new of the earlier V0 calculation.

## 1. X-sector receipt

The subgroup Aut(X)_(D_X) has the direct product X_new × <s_a> from the divergence paper's X normalizer calculation, where the central automorphism s_a sends x→xz^{a*(x)}. Denote projection to this factor by epsilon_X. On a central automorphism x→xz^{chi(x)}, epsilon_X is chi(x_a): central displacements of the two outside simple-root generators are inner, effected by the E13 and E24 transvections of UT4(2). The inner group is killed by epsilon_X.

Define on the action-kernel normalized middle parameters
```
f_a(eta) = lambda(x_a) + epsilon_X(sigma) z ∈ K_D⊕<z>=Z.
```
In a composition the lambda-parameter combines as lambda∘sigma' + g lambda'. The middle generator has invariant abelianization coordinate under sigma', so lambda∘sigma'(x_a)=lambda(x_a). Since g fixes K_D, the K_D part is additive. The additional X-central cross term from mu evaluated on lambda' vanishes because mu kills K_D. Thus sigma composes without that extra term, and epsilon_X is additive. This proves f_a is a homomorphism on the action kernel.

Conjugating by the section of P changes lambda(x_a) by the prescribed linear map on K_D, and adds the z component mu_P(lambda(x_a)) to epsilon_X. The latter assertion follows from epsilon_X(s_chi)=chi(x_a). Hence f_a is P-equivariant.

## 2. Newest transvection receipt

The earlier full crossed-map calculation says q(y_0) always lies in K_D, with p_new freely mapping there. Define
```
f_p(eta) = q(y_0) + mu(y_0) z.
```
The element y_0 belongs to the bank kernel. For beta conjugation by y,
```
q(beta(y_0)) = rho(y) q(y_0) + (1-rho(y_0))q(y) = q(y_0).
```
The first equality is the crossed identity; the second uses q(y_0)∈K_D and rho(y_0)=1. Consequently the q-component evaluated at y_0 is additive on A0. In the mu-component the extra composition term mu(q'(y_0)) is zero there, while mu restricted to Y is an ordinary character and so is invariant under beta. Thus f_p is a homomorphism. Conjugation by the P section changes q(y_0) by its indicated linear block and adds to mu(y_0) exactly the z-shear on q(y_0); this proves equivariance.

## 3. Descend through both normalizing levels

These receipts on the normalized middle group are genuine homomorphisms on the full action kernel, not expressions requiring external choices of representatives. At each of the two G(U,M,C,j) normalizations, projection onto the middle group modulo j(C) is a homomorphism: the sole correction in the covector/translation relation is j(w(v)), killed in this quotient. For the automorphism forms the marked image j(C) is the inner action of the mark. Both receipts kill inner conjugations by the marks: lambda and mu are zero for conjugation by the marked X and Y elements, epsilon_X kills inner X-automorphisms, and conjugation by d∈D has q(y_0)=(1-rho(y_0))d=0. The inner linear subgroups are killed by projection. At the inner folded level the remaining mark consists of D and D_X and the previous U_0⊗f, precisely these cases. Thus the receipts descend through the two indicated quotients and give homomorphisms A0→Z. The P section acts by the same explicit middle maps, so equivariance descends as well.

By Euler's split test each of f_a,f_p extends to a crossed map A→Z. On the invariant central displacement subgroup S=Z⊗C they evaluate respectively
```
f_a(s_(w,chi))=chi(x_a) w,
f_p(s_(w,chi))=chi(y_0) w.
```
For the a receipt, the z component is precisely the s_a projection and the K_D component is lambda; for the p receipt they are mu and q. The two resulting functionals on C are independent, since x_a and y_0 belong to the independent X and Y character summands. They are the two remaining candidate functionals in the cutoff.

## 4. Exact common fixed rank for the reverse-shear family

For m>=2 the upper bound two from the alternating contraction and the two explicit receipts give equality. The common fixed center for the subgroup generated by GL_l and *all* reverse translation automorphisms is therefore
```
W ⊗ < b*+c*, chi_p, outer bank characters >,
dimension = 2(m+2).
```
For l=4 the center of F has rank 2m+16; this visible automorphism subgroup removes exactly twelve independent directions from its common fixed subspace (eight translation directions and four displacement directions). The rank-one bank still has an additional candidate outer character, and the full automorphism group can impose further restrictions. In particular we have not shown that this subspace is characteristic under the entire extension-code stabilizer.

The [mixed integral comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), [same-frame K4 repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and [observation gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivated obtaining the functional from two different types of local coordinate rather than discarding the central cross term. Here the z correction to each receipt is exactly what makes it equivariant under the shears.

This is a finite exact restriction-image calculation for the actual twisted successor, not an automorphism-tower halting reduction.
