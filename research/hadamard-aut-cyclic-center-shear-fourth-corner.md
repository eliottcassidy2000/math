# The fourth corner of a split cyclic center

Let p be odd, A=C_(p^T), T≥1, and J centerless finite. Set b=v_p(exp(J_ab)), d=max(1,min(T,b)), and M=Hom(J_ab,A). The following is an ordinary automorphism calculation, not a model for an externally chosen update.

Every automorphism of A×J is uniquely (u,φ,f): it takes (a,j) to (u(a)+f(j),φ(j)). Indeed the center A is characteristic, the quotient map induces φ, and the discrepancy is a homomorphism into A. Thus Aut(A×J)=M ⋊ (U(A)×Aut(J)); the action is (u,φ)·f=u f φ⁻¹.

Since J is centerless, so is Aut(J): an element in the center commutes with all inner conjugations, hence fixes each element of J. Commuting with (−1,id) forces the shear component of a central element to vanish, since 2 is a unit on M. Consequently the full center is {u: (u−1)M=0}, where the union of all shear images generates A[p^b]. Its p-part is cyclic of order p^(T−d). If b=0 the prime-to-p factor of order p−1 also survives; otherwise it does not.

The same −1 inversion places every shear in the commutator subgroup. The p-primary abelianization is therefore C_(p^(T−1)) × (Aut J)_ab,p. Into that first cyclic coordinate the central p-part injects as the subgroup of multiples of p^(d−1). In particular the central p-part splits as a direct factor exactly when d=1 or d=T: necessity follows from the displayed abelianization, and sufficiency from the scalar projection or the triviality of the factor.

This gives an exact missing datum for the arithmetic tetrahedron. Arithmetic + comes from adding shears, × from composing scalars, and exponentiation iterates the scalar action. The fourth operation is not another numeral operation: it is the incidence map f:J_ab→A tested by (u−1)∘f. In the user's f,+,×,g notation one can take g to be the scalar multiplication endomorphism. Knowing the two ends (center and quotient) separately without that action does not give the centralizer test. For the Pythagorean analogy, two coordinates determine the missing leg only after a metric, here replaced by the indicated action, is specified.

At p=3, T=3, b=0,1,2,3 the full center orders are 18,9,3,1 respectively. For a centerless example with b=2 take the additive group of F_64 acted on by its subgroup C_9 of scalar units. Nonidentity scalar multiplication has no nonzero fixed point; both centerlessness and abelianization C_9 follow. At b=2 the 3-center is C_3 and does not split off. Exhaustive scalar enumeration verified the counting formula for p in {3,5,7}, T=1 through 5, b=0 through T+1 (75 cases).
