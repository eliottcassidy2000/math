# Pass202 — p-primary critical group is an elementary moment defect
Roots: branch holonomy modular subquotient, coprime field clocks, cyclotomic denominator tower. Pure math.

Let G_D prime p offset graph of pass201, 2<=k<p. Let m be the least positive integer j with Σ_(d,e∈D)(d-e)^j ≠0 mod p. It exists with 2<=m<=p-1, even: nonzero difference multiplicities are ≤k<p and not all zero, so the Vandermonde on F_p prevents all moments (including zeroth of k²δ0-minus-count vector) from vanishing. Odd moments cancel. The polynomial f(X)=k²−Σ X^(d-e mod p) has multiplicity exactly m at X=1 modp, since binomial coefficients through degree p-1 are triangular rescalings of powers.

Write Laplacian in 2×2 block form [kI,-A;-A^t,kI]. Since k invertible modp, Schur complement reduces nullity to multiplication by f on Fp[X]/(X^p−1)=Fp[X]/(X−1)^p. Nullity is exactly m, so the critical group has p-rank m-1 (remove the constant free dimension).
At ζ primitive pth root, the same binomial expansion shows v_(1−ζ)(f(ζ))=m: terms lower than m have coefficients divisible by p (valuation p-1) and also a positive power of ζ-1; constant is exactly zero, so none can cancel the leading order even if m=p-1. The real cyclotomic norm of f(ζ) therefore has p-adic valuation m/2. By pass201 τ=(k/p)Norm², v_p(τ)=m-1. The p-primary order and p-rank now match, giving
critical_group(G_D)[p^∞] ≅ (Z/p)^(m-1).
No hidden higher p^2 carry survives.

At k3 normalize D={0,1,t}, t≠0,1. Second moment 4(t²−t+1), so p-primary rank one except t²−t+1=0. In that exceptional primitive-sixth-root geometry (p≡1 mod3), t^3=-1 and t−1=t²; fourth moment 2(1+t⁴+t⁸)=0, sixth moment 6≠0. Thus m=6, p-primary rank FIVE exactly. At p7 t3 this is the Fano difference-set Heawood graph with tree count 3·7^5; the same rank jump persists at p13,19,... without needing a Fano plane. The degree-3 three-offset carrier therefore has a precise 1→5 Smith transition dictated by the quadratic/hexagonal moment, rather than a coincidental numerical list.
