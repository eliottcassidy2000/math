# Unipotent Frobenius connections on the integral curved Habiro model

December 10, 2026. In the explicit mixed-characteristic curved lift, any finite list of Frobenius-fixed degree-one log classes occurs as the successive extensions of a *Frobenius-equivariant* upper-triangular flat connection. The underlying connection admits a trivialization modulo every p^m. Its Frobenius data, by contrast, are detected by finite reductions, and have an exact nonabelian normal form. This strengthens the [nonequivariant unipotent construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796910999195409) and uses the [global fixed-class computation](fermat_habiro_curved_global_unit_frobenius_spectrum_20261210.md). Everything here is for the coefficientwise log complex and its monomial Frobenius lift, not Scholze's actual chart or an asserted equivalence with a crystalline category. For unit-root background see [Katz](https://numdam.org/articles/10.24033/asens.1490/).

## 1. A Frobenius matrix determines its connection

Let M be the lifted curved ring and F its monomial Frobenius pullback. On degree q log forms the pullback is divisible by p^q. Let U_n be upper-unitriangular matrices. Use column sections, connection d-H, and semilinear Frobenius B F for B in U_n(M). Horizontality is exactly
\[
H=dB\,B^{-1}+B F(H)B^{-1}.
\]
The affine map on the right is p-adically contracting in its linear part, so there is a unique solution among strictly upper-triangular log one-forms. More explicitly, put
\[
G_m=B F(B)\cdots F^{m-1}(B).
\]
The finite gauges H_m=dG_m G_m^{-1} satisfy the same recursion with H_0=0. The increment H_{m+1}-H_m is
\[
G_m F^m(dB B^{-1})G_m^{-1}\ \in p^m C^1.
\]
Thus H is their p-adic limit, and is flat since dH_m=H_m∧H_m and d and multiplication are p-adically continuous. Modulo p^m, H is exactly H_m and G_m is an integral finite-level trivializing gauge of the underlying connection. No convergence of G_m itself is required.

For the entry of B in position (i,i+1) write b_i. On the first superdiagonal the affine equation is scalar, so H_{i,i+1}=(1-F)^{-1}db_i. The previous fixed-class theorem makes this map surjective onto the entire integral fixed H¹ as b_i ranges in M. The higher entries of B can initially be zero. This gives the claimed simultaneous realization in any finite length, not just an invariant first-superdiagonal after forgetting the rest of the Frobenius action.

Changing basis by P in U_n(M) takes B to P B F(P)^{-1} and H to dP P^{-1}+P H P^{-1}. The latter transformation is automatic from uniqueness once the former is specified. We classify these filtered objects and filtration-preserving gauge maps inducing the identity on their rank-one graded pieces.

## 2. An exact orbit normal form

Let V be the additive module of constants plus curved-admissible coefficient families on primitive lex-negative exponents. The unweighted ray-sum calculation gives
\[
M=V\oplus(1-F)M,\qquad \ker(1-F)=\mathbf Z_p.
\]
For the kernel statement, on every nonzero p-ray a first coefficient killed by 1-F is zero and the recursion forces all later coefficients to be zero. These two statements hold as well modulo p^m by the same support calculation over Z/p^m. No closure is taken.

Every B is gauge equivalent to a B_* with all strict upper entries in V. Filter the unipotent group by superdiagonal distance. At step k use P=1+X with X supported on the kth superdiagonal. On that diagonal the change is exactly X-F(X); lower diagonals are unchanged, and changes to higher diagonals will be treated later. The additive direct sum therefore gives the normalization at each of the finitely many steps.

Two normalized matrices B_* and B'_* are equivalent precisely by ordinary conjugation by a constant upper-unitriangular matrix. In fact *every* twisted gauge between normalized matrices is constant. Induct on superdiagonal distance, assuming P has constant entries below distance k. Choose a constant matrix P_0 with those same lower entries and factor P=P_0 Q. Then Q has zero entries below distance k. Replacing B'_* by P_0^{-1} B'_* P_0 preserves normality (constant matrix multiplication gives only constant linear combinations of strict upper entries, plus constants). The kth-diagonal gauge equation now says that the difference of two entries of V equals Q_{i,i+k}-F(Q_{i,i+k}). Both sides must vanish. The kernel statement makes the kth entries of Q, and hence of P, constant. This proves the groupoid classification
\[
\{\text{normalized strict upper arrays in }V\}\ /\!/\ U_n(\mathbf Z_p)
\]
with ordinary conjugation, even though V is merely an additive module, not asserted to be a subring.

For n=3 write the strict upper entries as (a,b,c)=(B_{12},B_{23},B_{13}). A constant conjugator with first-superdiagonal entries x,y keeps a,b unchanged and changes c to c+x b-y a. Thus, for fixed a,b in V, the isomorphism classes of central entries are exactly V/(\mathbf Z_p a+\mathbf Z_p b). For instance a=u^{-1}, b=u^{-1}t give independent fixed classes, and c=0 and c=u^{-1}t² give two inequivalent Frobenius extensions with identical successive log classes. The underlying connections of both are trivial modulo every p^m.

## 3. The finite-precision contrast

The normal form over Z/p^m is compatible with reducing any integral normalized matrix. If two integral objects are isomorphic modulo every p^m *with their Frobenius data*, each finite isomorphism is constant by the same induction. The subsets of U_n(Z_p) whose reductions effect the required conjugacy at precision m are nonempty closed nested sets (constant matrices lift). Compactness gives one integral conjugator. Alternatively, any compatible system of finite-level isomorphism classes comes from an integral normal form: successively adjust each next normalized representative by a lifted constant conjugator to make the representatives themselves compatible, and pass to the limit in the coefficients. Hence finite levels recover exactly the Frobenius-equipped isomorphism classes while, after forgetting Frobenius, every one of the finite-level connections considered here is trivial. The distinction does not require a comparison functor outside this explicit model.
