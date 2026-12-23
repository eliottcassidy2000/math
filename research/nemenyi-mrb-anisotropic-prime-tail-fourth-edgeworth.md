# Signed MRB anisotropic tail: exact first non-Gaussian density correction

Standalone mathematics pass 000070 (manifest sparse-LPN PKE, source methods excluded). Returns to the MRB signed prime-phase family from earlier research and combines its Walsh estimates with the new Pollock prime-tail smoothing approach. No security application.

Use the archived signed same-frame model: θ_2=0, θ_p=a ε_p (a fixed nonzero real number, independent fair signs). Condition on all signs through P. Center D by its exact conditional mean and divide Re and Im by the signed scales c_R(P)σ4(P), c_Iσ2(P) from the earlier anisotropic Gaussian theorem. Let Z_P denote this centered two-vector, Σ_P its exact conditional covariance, and δ²=(log P)/P. Its limiting covariance is Σ=(1,√3/2;√3/2,1).

## Edgeworth theorem
Uniformly over all prime prefixes, the normalized conditional density has the expansion, in sup norm of every fixed-order density derivative,
 f_P(x)=g_(Σ_P)(x)−δ²/12 · L_4 g_Σ(x)+o(δ²),
where g is the centered Gaussian density and the fourth-order operator is
 L_4 = ∫_1^∞(√3 u^−2 ∂_R+u^−1 ∂_I)^4 du
     = Σ_{i=0}^4 binom(4,i)3^(i/2)/(3+i) ∂_R^i ∂_I^(4−i).
Thus the characteristic polynomial's first correction is a universal signed prime integral, not an independent marginal kurtosis. For example the fourth cumulants to leading order are κ_RRRR=−(18/7)δ², κ_IIII=−(2/3)δ², and κ_RRII=−(6/5)δ². Exact covariance centering matters: it absorbs the lower-order singleton and prime-distribution errors, which need not be smaller than δ².

## Proof
The earlier Walsh expansion of the centered real and imaginary tails gives exact singleton coefficients with the uniform approximations
 b_p^R = c_R(P)/(p²−1)+O_a((log p)²/p³),
 b_p^I = c_I/(p−1)+O_a(log p/p²).
After dividing by the stated signed scales, denote the singleton vector by w_p and the residual (higher Walsh orders) by H. The archived mixed coefficient estimate for a set S of r≥2 tail primes is
 |h_S|≤e^(1/e)|a|^r ζ(r)∏_{p∈S}(p^r−1)^−1.
Square, sum by Walsh orthogonality, and majorize using (p²−1)^−2. The exponential series starting in order2 gives unnormalized L² norm O_a(Σ_{p>P}p^−4)=O_a(σ4²). Therefore normalized ||H||₂=O_a(σ4)=O_a(P^−3/2(log P)^−1/2), much smaller than δ². H is orthogonal to the singleton linear sum. Its covariance contribution is O(σ4²), negligible at the required order.

With a fixed two-frequency vector ξ=(ξ_R,ξ_I), prime number theorem partial summation implies
 δ^−2 Σ_{p>P}(ξ·w_p)^4 → ∫_1^∞(√3 ξ_R u^−2+ξ_I u^−1)^4 du,
uniformly over prefixes and as a polynomial in ξ. Indeed normalized singleton weights at p=Pu are δ times (√3/u²,1/u), uniformly with relative additive errors tending to zero, and the prime counting measure after rescaling is asymptotically (P/log P)du. Tail domination follows from fourth-power integrability. Also Σ||w_p||^6=O(δ^4), max||w_p||=O(δ). On frequencies |ξ|≤R=(log P)^6 all angles are small, and the expansion log cos y=−y²/2−y⁴/12+O(y⁶) gives the displayed fourth-order correction to the independent-sign characteristic function. Replacing its covariance by Σ_P incurs negligible error because the higher Walsh covariance is O(σ4²). Gaussian domination for the truncated Fourier error follows from uniform positive definiteness of Σ_P and |ξ|δ→0; the sixth-order remainder is O(δ^4|ξ|^6) in the exponential, controlled with a fixed fraction of the quadratic Gaussian decay. The approximation of the quartic tensor has o(δ²) coefficients, so polynomially weighted Gaussian errors are o(δ²) in L¹.

For the full law the characteristic function differs from its centered singleton characteristic function by at most |ξ|·E|H|≤C|ξ|σ4. Integrating over |ξ|≤R with any fixed polynomial weight gives O(σ4 R^N)=o(δ²). For |ξ|>R, the archived uniform conditional joint Fourier bound, derived by freezing a larger prime prefix and using the multiplicative Walsh norm, is at most C exp(−c√|ξ|/log(2+|ξ|)) (Gaussian in the central region). Its tail beyond R is superpolynomially small in P, even with any fixed polynomial weight. The same argument without the Walsh correction bounds the singleton characteristic function there; alternatively compare its expansion only on the growing disk and bound the Gaussian approximant outside. Thus Fourier inversion with polynomial weights proves the claimed uniform derivative expansion. The cumulant constants follow by differentiating the quartic polynomial (or expanding independent sign cumulants); mixed moments of H are negligible at order δ² since its normalized deterministic Walsh bound is o(1) and its L² size is O(σ4), while the singleton moments of each fixed order are uniformly bounded.

## Structural bridge
The prime coefficient geometry gives one exact fourth-order anisotropic tensor rather than a product of univariate corrections. The 3/4 cross variance from the earlier Pythagorean pair is replaced by a family of rational integrals with denominators 3,4,5,6,7. Three roots from old research: the 9/4 matrix multiplication / 3/4 rail, the 4th-powers-suffice symbolic certificate, and Ramanujan's −1/12 (now the actual fourth coefficient of log cos). The just-proved Pollock cap-tail smoothing also uses a prime Fourier integral, but the MRB tail is genuinely nonlinear and needs the Walsh orthogonality. No irrationality assertion for the untwisted MRB constant follows.

Previous proofs: https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-mrb-anisotropic-prime-tail-gaussian.md and https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-mrb-signed-prime-phase-smooth-imaginary-law.md .
