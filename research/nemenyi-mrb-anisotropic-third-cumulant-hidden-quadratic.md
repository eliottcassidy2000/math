# MRB anisotropic tail: hidden second chaos and exact skew tensor

Standalone pure mathematics pass 000071 (manifest sublinear gap-BDD PKE; source methods excluded). The fourth-order Edgeworth correction just proved comes from fair singleton signs; the smaller, nonzero third cumulant detects the actual nonlinear coupling. This derives it rather than supposing a jointly Gaussian model.

Retain the signed-prime MRB setup and exact conditional centering. Denote the two normalized real and imaginary coordinates by Z_R,Z_I; use the signed scales c_R(P)σ4(P), c_Iσ2(P) and ρ=√3/2 as previously defined. Let L_R=Σ_{p>P} ε_p/[(p²−1)σ4], L_I=Σ_{p>P} ε_p/[(p−1)σ2]; their variance is one. Set
 β_P=a²η(2)/(2c_R(P)).
For the exact higher-than-singleton Walsh part H after normalization, uniformly over all prime prefixes,
 H_R=β_P σ4 (L_R²−1)+o_{L²}(σ4),    H_I=o_{L²}(σ4).
This is an actual second-chaos term with signed coefficient determined by the observed prefix, invisible in the limiting Gaussian density.

Consequently for arbitrary fixed ξ,ζ the centered third cumulant obeys
 κ3(ξ Z_R+ζ Z_I)=6β_P σ4 ξ(ξ+ρ ζ)²+o(σ4)
uniformly over prefixes. Thus the four third-tensor components, in order RRR,RRI,RII,III, are
 σ4 β_P (6,4ρ,2ρ²,0)+o(σ4).
The skew sign on the signed real normalization is the sign of c_R(P), which is that of the prime-3 mark; there is a genuine marked difference despite the same leading Gaussian covariance.

## Proof of the second chaos
For distinct odd tail primes p,q, the exact coefficient of ε_p ε_q in the unnormalized tail is obtained by expanding each phase exponential in sine/cosine. Its leading real term is
 −a² Σ_{n≥1}(−1)^n v_p(n)v_q(n)/n²
 =a²η(2)/[(p²−1)(q²−1)],
where η(2)>0. This is the absolute-convergent double valuation-factor identity from the earlier signed-MRB proof. The remaining factors in the nth term differ from their leading replacements by O_a(log n/n) uniformly in the fixed prefix and all other marks, including the nth radical root factor, head exponential and other tail cosines. Replacing the two sines by their linear terms costs no more at this precision. Hence the complex error in this coefficient is O_a(log(pq)/(p³q³)), by expanding the valuations and summing multiples of p q with n^−3 log n. In particular there is no leading imaginary quadratic coefficient.

Summing the squared coefficient error over p<q using the prime number theorem gives L² error O_a(P^−5) before normalization (a bound over all integers also suffices for negligibility). Coefficients of order r≥3 satisfy the archived product bound e^(1/e)|a|^rζ(r)∏_{p∈S}(p^r−1)^−1. Squaring and summing starting at r=3 gives even smaller order O_a((Σ_{p>P}p^−6)^(3/2)) in L². Divide by the signed scales, which are uniformly separated from zero after factoring σ4 or σ2. Therefore the leading real contribution is
 [a²η(2)/(c_R σ4)]Σ_{p<q} ε_p ε_q/[(p²−1)(q²−1)]
 =β_P σ4(L_R²−1).
This proves both L² assertions.

## Third cumulants
Let S be the exact normalized singleton linear combination in direction (ξ,ζ). It is invariant in distribution under global sign reversal, so ES³=0. Its difference from ξ L_R+ζ L_I tends uniformly to zero in L^r for each fixed r by the earlier singleton estimates and the usual independent-sign moment bounds. By uniform convergence of fourth moments, joint real/imaginary singleton covariance converges to (1,ρ;ρ,1). Hence E[S²(L_R²−1)]→2(ξ+ρζ)², from the Gaussian fourth-moment formula (or direct Rademacher expansion, since the maximum weight vanishes).

The normalized higher Walsh part has L² norm O(σ4) and deterministic sup norm o(1) from its summable coefficient bound. Consequently cubic terms involving two or three copies of it are o(σ4), by Cauchy–Schwarz and bounded singleton L². The leading third moment is 3ξβ_P σ4 E[S²(L_R²−1)] plus o(σ4), as asserted. Since the whole vector is centered, these are its third cumulants. No independent-noise approximation is made.

## Size and meaning
The skew is on scale σ4~(3P³ log P)^−1/2, smaller than the even fourth-order correction δ²=log P/P. This explains why the leading Edgeworth expansion was purely fourth order even though the original complex tail is nonlinear. At the next odd scale the interaction is a named rank-one quadratic of the real Gaussian coordinate. The Pythagorean projection coefficient ρ and orthogonal 1/2 from the earlier anisotropic tail now reappear in a skew tensor, not just its covariance.

Three fresh archive links: the twin-prime sandwich {2,4,8} becomes the actual two-sign/degree-four/third-cumulant hierarchy, the degree-two Moore parent-with-children tetrahedron is encoded by a second-order pair coefficient, and the marked odd cycle vs paired converse orbit distinguishes the sign of the prime-3 prefix. The peer Pollock finite-field quadratic tangent moment also shows why the third moment detects information erased by the variance. This is a theorem for a signed radical phase law, not a claim about irrationality of the original MRB constant.

References: previous edgeworth proof https://github.com/eliottcassidy2000/math/commit/89fc0022d1551e863626e9eb0acaac9ed1728b67 and archived joint Gaussian tail https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-mrb-anisotropic-prime-tail-gaussian.md .
