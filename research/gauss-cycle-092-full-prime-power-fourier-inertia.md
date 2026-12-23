# Cycle 092 — full prime-power Fourier inertia, every Smith stratum

Manifest 000092 title only. Pure finite harmonic algebra. Roots: [Ferrers Jordan and integral Smith](https://github.com/eliottcassidy2000/math/commit/97e0e7bc419ac2d66d9184671560453b2d3fb279), [high-socle quotient cuts](https://github.com/eliottcassidy2000/math/commit/5ec3116bf7d91f139108a229ca8e7e9b7c83ad8b), [K5/K3,3 joint cycle seam](https://github.com/eliottcassidy2000/math/commit/a2ddb2295703402207bf29ae5246d517c66b9a76). Completes 091 field inertia at every ramified height.

THEOREM. R=Z/p^h (also finite chain rings with residue size p), a<=b, z=p^s>0, dual W matrix, k=minimal generator count of its row module K. Then Fourier coefficient of K_s(X)=|im X|^-s has sign EXACTLY sign of prod_{i<k}(z-p^i), including zeros. All other Smith coordinates affect magnitude only. In fact after factoring the signed product, the residual is a polynomial with nonnegative coefficients in t=z p^-b, strictly positive for t>0.

Proof starts from 089's exact Fourier formula
 hatK_s(W)=p^-has sum_{U>=K} |U|^(s-b) prod_(i<g(U))(1-p^i/z).
Put A=R^a/K, S=(socle R^a+K)/K. By Smith decomposition, A has n=a-k free height-h factors plus shorter factors, and S is precisely the socle of those free factors, dimension n. For Q=U/K, g(U)=k+dim(Q∩S): the generator number equals dimension of socle of U, and Q∩S is its socle quotient by socle of K. Factor p^-has |K|^(s-b) prod_(i<k)(1-p^i/z) out. Remaining polynomial
 R(t)=sum_{Q<=A} t^len(Q) prod_(i<dim(Q∩S))(1-p^(k+i)/z).
Expand product using the q-binomial formula on subspaces D<=Q∩S, with Mobius=(-1)^d p^(d(d-1)/2). Interchange Q,D. Since len D=d and t=z p^-b, the coefficient z^-d p^(kd) t^d becomes p^((k-b)d) exactly. Therefore
 R(t)=sum_{d=0}^n [n d]_p (-1)^d p^(d(d-1)/2+(k-b)d) F_(A/D)(t),
 where F_B(t)=sum_{Q<=B} t^len Q.
Every d-subspace D of S is equivalent under automorphism of free part; A/D has same column counts lambda'_i as A for i<h, but last column n-d.

Now expand by submodule type mu. For module type lambda the submodule multiplicity of type mu is
 prod_{i=1}^h p^(mu'_(i+1)(lambda'_i-mu'_i)) [lambda'_i-mu'_(i+1) choose mu'_i-mu'_(i+1)]_p.
Self-contained proof: count injective homomorphisms of chosen cyclic generator module M_mu into A, divide by |Aut M_mu|. Injection iff restriction to socle injective. Generator of order p^j maps into A[p^j], its highest p-power has choices in the nested socle subspace of dim lambda'_j, with p^(sum_{i<j} lambda'_i) lifts. Choose generators in descending order, their highest-power images independent; count for c_j=mu'_j-mu'_(j+1) such generators is product_{v<c_j}(p^lambda'_j-p^(mu'_(j+1)+v)). Divide by same expression for lambda=mu and multiply lifts. This gives exactly displayed formula, since sum_{j>i}c_j=mu'_(i+1).

For fixed mu in F_(A/D), only its LAST binomial depends on d, equal [n-d choose r]_p, r=mu'_h. The unsigned remaining factor C_mu is nonnegative independent of d. Thus the coefficient contributed by type mu to R(t) is C_mu times
 sum_d [n d][n-d r](-1)^d p^(d(d-1)/2+(k-b)d)
 = [n r] prod_{i=0}^{n-r-1}(1-p^(k-b+i)).
This is the finite q-binomial theorem using choice identity. Every product factor strictly positive because k-b+i <=a-b-1<=-1. Hence residual has nonnegative coefficients and positive constant (type0). This completes full sign theorem including all ramified layers.

Numerical illustration a=b=2,p=2,h=2: multiply normalized Fourier polynomial by 4^2*z^4 (equivalently sum integer characters times z^ker-length). At dual Smith valuations (0,0),(0,1),(1,1) polynomials factor respectively z²(z-1)(z-2), z(z+4)(z-1)(z-2), (z²+12z+16)(z-1)(z-2); for rank-generator1 shapes (0,2),(1,2) factor z(z²+2z+8)(z-1), (z³+10z²+24z+32)(z-1). Thus all rank-two Smith strata have exactly the same real sign changes, not just same zeros. These agree with direct character sum in 089; proof general. CRT extends by tensor product signs over mixed moduli.

This is a stronger precise local comparison positivity statement than field-only rank tests: valuations contribute to positive residual magnitude, generator count alone decides FREE versus signed phase. No assertion that it supplies the global Weil intersection structure or GRH.
