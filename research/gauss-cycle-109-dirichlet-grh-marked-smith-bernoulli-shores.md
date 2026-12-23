# All Dirichlet GRH via two marked rank-two Smith Bernoulli shores

Cycle 124/223 · 000109 (manifest only; independent arithmetic probability). Rank-two largest actual Smith invariant gave exact RH equivalence. A single Dirichlet twist of that invariant detects only square characters in the denominator. The repair is to retain the hidden Bernoulli bit in the local top-gap distribution and use two signed shores.

Fix c≥1, p prime, t=1/p, q=t^(c+1), v=t^(c+2). In a Haar 2×(2+c) matrix, the smallest Smith row is geometric at v² (all entries divisible by p); after dividing its common content, the gap d=λ_1−λ_2 is independent of that row, by Haar scaling at the first nonzero entry level. From the exact pgf in 106 it has pgf (1−q)(1+vx)/[(1+v)(1−qx)]. Thus d=G+B in law with independent geometric G at q and Bernoulli B of probability v/(1+v). The mark B can be sampled given d: if d=0 it is 0; if d≥1 its probability of 1 is exactly v/(q+v)=1/(p+1). This retains the bit the unmarked row fails to identify.

Across primes the B's are independent and their squarefree product S=∏p^B is finite almost surely. Its mass is proportional to m^(−c−2) on squarefree m, with normalizer K=ζ(2c+4)/ζ(c+2). Take two independent copies of the bank B_p,C_p. For any Dirichlet character χ, choose any per-prime square root ψ_p²=χ(p) (ψ_p=0 if χ(p)=0). No global character square root is required. Put X=∏p^(B_p+C_p) and signed/complex weight V=∏ψ_p^(B_p)(−ψ_p)^(C_p) (0^0=1).
Then exactly
  E[V X^(−s)]=K² / L(2s+2c+4,χ),
initially in the absolute expectation region Re s>−c−1. Local identity:
 E[ψ^B(−ψ)^C p^(−s(B+C))]=(1+ψ v p^(−s))(1−ψ v p^(−s))/(1+v)²=(1−χ v²p^(−2s))/(1+v)².
This is independent of the square-root choices. The two unlike one-bit cases cancel at every prime; the matching cases read precisely the missing squarefree sign. Equivalently E[V 1_(X=m²)]=K² μ(m)χ(m)m^(−2c−4), and the signed expectation at nonsquare X is zero. This statement follows by expanding the absolutely convergent Euler product. The same mark does not introduce a nonintegral matrix.

The independent local gluing is also forced if one asks to preserve both Bernoulli marginals and the exact two coefficients at exponents 0 and 2 for a prime not dividing the conductor: exponent 2 has coefficient −χ P(B=C=1), requiring P(11)=[v/(1+v)]². The two marginals then uniquely give the independent table. A same-bit coupling would give the wrong square scale.

## GRH equivalent at square knots for every primitive χ
Let w(u)=exp(−log²(u)/2), Ψ_χ(x)=E[V w(X/x)]. Then GRH for L(s,χ) is equivalent to
 Ψ_χ(n²)=O_(χ,c,ε)(n^(−2c−7/2+ε))
for every ε>0, for all sufficiently large n. The bound is on complex modulus. There are no main terms or numerator cancellations. This includes the odd characters missed by the naive single twist.

Indeed Mellin inversion is W(s)K²/L(2s+2c+4,χ), with W(s)=√(2π)e^(s²/2). Under GRH the denominator is zero-free in Re>1/2; the same log-disk Borel–Carathéodory estimate in 107 gives polynomial reciprocal growth on fixed strips strictly inside this region, for a fixed conductor. Shift to Re s=−c−7/4+η. Gaussian decay gives the required bound. Standard analytic and symmetry properties of primitive L-functions are summarized in [DLMF §25.15](https://dlmf.nist.gov/25.15). Conversely Mellin transform of a continuous bound supplies analytic continuation to that half-plane, and W never vanishes, ruling out any zero Re ρ>1/2. Functional symmetry (also using conjugation for complex χ) gives GRH.

For completeness square knots do imply the continuous bound with just **two** adjacent nodes. Since |V|≤1, the absolute probability X tail dominates |Ψ|. Each squarefree S has tail O(x^(−c−1)) by comparison to the unrestricted exponent c+2 law. Their independent product has tail O(x^(−c−1)(1+log x)) by truncating one factor's moment, exactly as in 101. The dyadic Gaussian derivative argument of 107 gives |Ψ_χ^(j)(x)|=O(x^(−c−1−j)(1+log x)) for j≤2. Linear interpolation between n² and (n+1)² therefore has error O(x^(−c−2)(1+log x)), sufficient for the claimed threshold. The small-x Mellin transform is entire as before. One-sided inequalities for real χ need additional care about possible real zeros, so this proof uses the two-sided modulus criterion.

## Historical links
- [selective quadratic twist on four marked elliptic factors](https://github.com/eliottcassidy2000/math/commit/952d47872252142b228975ac7b4e2b42393617cc)
- [index-four two-hole lattice and metric stabilizer](https://github.com/eliottcassidy2000/math/commit/f6463f245faee963daa626b2d4669d236e263bab)
- [all-scale two-vertex overlap decoder via p-adic bridge](https://github.com/eliottcassidy2000/math/commit/c21b6d89a9082f94661d66c6d04e862839aedc34)

This realizes an arbitrary Dirichlet reciprocal L as an exact signed expectation over two independently marked rank-two arithmetic charts. The reciprocal itself is classical; the new dictionary is the hidden Bernoulli mark and forced scale-squaring gluing, with a discrete GRH criterion. It is not a proof of the bound or of GRH.
