# A mixed-characteristic curved Habiro lift, with a Frobenius-fixed inverse-limit defect

December 10, 2026. The [curved support model](fermat_habiro_curved_support_solid_model_20261210.md) was constructed over F_p and satisfies two complete Habiro nullsequences. It has a p-torsion-free Z_p lift in which both full sequences still converge, together with a lift of Frobenius. Its coefficientwise logarithmic de Rham complex, however, has a nonzero Frobenius-fixed H¹ class invisible modulo every p^N. The result concerns this explicit model and log complex, not Scholze's actual analytic ring or its derived analytic de Rham theory.

## Integral coefficient completion and Frobenius

Use the same increasing concave cutoff f from the characteristic-p construction, with f(n)=o(n) and f(n log n)/n→∞. For any discrete ring C let R_f(C) be the completion of C[u^±,t^±] for the same additive monomial support neighborhoods. Its formal series have only finitely many nonzero coefficients outside each support cut. The support verification of continuity, finite convolution coefficients and completeness in the [original proof](fermat_habiro_curved_support_solid_model_20261210.md) uses no division and works unchanged for C=Z/p^N.

Set R̃=lim_N R_f(Z/p^N) with the inverse-limit topology. Equivalently its coefficients lie in Z_p, and outside each support cut all but finitely many coefficients vanish modulo each fixed p^N. Coefficientwise lifts of representatives show the reduction to any finite stage is surjective. Multiplication by p is injective, and division of coefficients divisible by p preserves the support condition because the check at precision N uses the original precision N+1. Thus the level-N quotient really is R̃/p^N, and R̃ is Z_p-flat and p-adically complete as a ring. The working topology also retains the curved support topology at each level; it is not just the p-adic topology.

Frobenius lift Φ leaves the Z_p coefficients unchanged and sends u↦u^p and t↦t^p. Exponent dilation is continuous and invertible on its image, by the original concavity estimates, and reduction mod p equals absolute Frobenius. Selecting exponent residues gives the same topological finite-free decomposition of rank p² over Φ(R̃); its finite algebra can be written using the two monomial pth-root equations. Neither the lift nor the decomposition constructs a comparison with an adic Habiro ring.

## The full two nullsequences lift, not just bounded prime-to-p subsystems

Write q=1+t. If d_i=p^{v_p(i)}, split over Z_p[[t]]
    1−q^i=t^(d_i)U_i(t)+p V_i(t),
where U_i(0) is a unit and V_i(t) is divisible by t. Such a split follows by separating coefficients below d_i using the characteristic-p leading term. At fixed precision p^N, its inverse is the finite expansion of (t^(d_i)U_i)^(-1) times the geometric series in −p V_i/(t^(d_i)U_i) through exponent N−1. Its least possible t-degree is at least −N d_i. The factors really are units in the inverse limit by these compatible inverses.

For the denominator sequence modulo any p^N, the support of u^floor(εn)/(1−q^n) is therefore in a=floor(εn), b≥−Nn. It tends to zero in each curved cut since f(Nn)=o(n). For the product sequence, expand ∏_(i≤n)(t^(d_i)U_i+p V_i) modulo p^N. At most N−1 factors can use a p V_i term. Each lost d_i is at most n, so all terms have t-degree at least
    S_p(n)−(N−1)n,  where S_p(n)=Σ_(i≤n)d_i=(1−1/p)n log_p n+O_p(n).
Thus u^(−kn) times the product tends to zero in every curved cut at fixed p^N, because f(S_p(n)−(N−1)n)/n→∞. Passing to the inverse-limit topology gives both full mixed-characteristic sequences, including every p-power index. This is finite-precision control uniform in n for each fixed precision, not a simultaneous estimate when N grows with n.

## A Frobenius-fixed class missed by every finite precision

Use the log complex of the commuting continuous derivations D_u,D_t that multiply a monomial u^a t^b by a,b. Its cochains are finite copies of R̃ with formal dlog u,dlog t. Consider
    ω = Σ_(n≥0) p^n u^(−p^n) dlog u.
It converges in R̃ and is closed. Modulo p^N only the first N terms survive, and each is d(−u^(−p^n)), so every finite reduction is exact.

If ω were exact in the integral complex, the coefficient of its primitive at every u^(−p^n) would have to equal −1, by applying D_u in characteristic zero. No element of R̃ has this infinite unit-coefficient negative tail in the b=0 row: modulo p it lies outside any sufficiently small curved cut in infinitely many sites. Thus [ω]≠0. The same argument modulo p^(j+1) for a hypothetical primitive of p^j ω shows it is not p-power torsion. Removing the finitely many exact terms with n<j and dividing the remaining series by p^j shows the class is infinitely p-divisible. It lies in the closure of exact forms, so disappears in the quotient by the closure. In the ordinary cohomology of this inverse-limit complex it is a genuine kernel class of H¹→lim H¹(mod p^N); by the inverse-limit exact sequence this is a lim¹ of finite-precision H⁰ (the cochain transition maps are surjective).

The pullback Φ on forms sends dlog u to p dlog u. It shifts this series by exactly one term:
    Φ(ω)=ω−u^(−1)dlog u,
and the omitted term is exact. Consequently Φ fixes the nonzero integral class, even though the class vanishes at every finite p-adic precision. More generally the same ray gives an injection of the quotient of all Z_p-valued sequences by sequences tending p-adically to zero into the invisible part of H¹, by putting the nth coefficient on p^n u^(−p^n) dlog u; exactness is precisely the curved support test on its primitive. Frobenius acts on that quotient by the shift. The presence of this invisible part is why a comparison must say whether it uses ordinary, separated, or derived analytic cohomology, rather than silently identifying them.
