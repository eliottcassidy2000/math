# MRB simultaneous dyadic Frobenius returns: a shared half-bit makes a rank-one correlation

Extend [the finite MRB normal closure](./shannon-mrb-full-normal-closure-dyadic-four-phase-wrap.md) and the [prime-index independent affine banks](./mrb-prime-radical-mask-return-independent-finite-banks.md). Let N≥8. For each prime q≤N/2, its dyadic radical factor q^(1/2^{s_q}) occurs in F_N, where s_q=v_2(M_q). For q odd, s_q=floor(log_2(N/q)); for 2, s_2≥3. At a good prime ℓ, mark a bit I_q saying the polynomial X^{2^{s_q}}−q is irreducible over F_ℓ, equivalently Frobenius on that root packet acts as one cycle of full length 2^{s_q}.

## Full-cycle criterion from the affine root comparison

The dyadic affine map is x↦a x+b on Z/2^s, with a=ℓ mod 2^s and b mod2 fixed by (q/ℓ). For s=1 it has a full two-cycle iff b is odd. For s≥2 the exact criterion is b odd and a≡1 mod4. Necessity: even b preserves parity, and if a≡3 mod4 then the square map x↦a²x+(1+a)b is identity mod4, incompatible with a full cycle of length2^s when s≥2. Sufficiency: if a≡1 mod4 the sum 1+a+…+a^{k−1} has v_2 equal to v_2(k) (by the elementary doubling identity, and odd k has odd sum). Then the k-iterate displacement is that sum times [(a−1)x+b], whose second factor is odd. Hence every point has exact period2^s. For q=2 and s≥3, the criterion can be written ℓ≡5 mod8.

The two groups of radical lanes are therefore
high: q≤N/4, s_q≥2;
low: N/4<q≤N/2, s_q=1.
Let h=π(N/4), l=π(N/2)−π(N/4).

## Exact joint density

For primes not dividing the fixed finite modulus 8∏_(odd q≤N/2) q, all reduced congruence classes have equal prime density (Dirichlet's theorem, or Chebotarev on the cyclotomic field). For each odd q, quadratic reciprocity multiplies (ℓ/q) by a fixed sign depending on ℓ mod4. Thus conditional on any ℓ mod8, the bits χ_q=(q/ℓ) for odd q are mutually independent fair signs, by CRT; they are also jointly independent of ℓ mod8.

Let C be the common guard ℓ≡1 mod4. It is fair. Given C=1, the bit for q=2 is fair (ℓ mod8=1 or5), independent of the odd q bits. Given C=0 every high-lane bit is zero. The low-lane bits are independent fair bits under both guards, since they have s=1 and only check nonsquareness.

Hence the entire joint Frobenius law is:
(I_q)_(high) = C·(independent h fair bits);
(I_q)_(low) = independent l fair bits, independent of the high vector.
The number of high full-cycle returns has distribution 1/2 δ_0 + 1/2 Bin(h,1/2).
In particular the density of simultaneous full cycles in ALL h high lanes is 2^{−h−1}, not 4^{−h}, despite the marginal density 1/4 at each high lane (and the low ones multiply by 2^{-l}).

For h distinct high lanes the covariance matrix is
(1/8) I_h+(1/16) J_h:
diagonal variance 3/16, off-diagonal covariance 1/16. Its eigenvalues are 1/8 (multiplicity h−1) and (h+2)/16 once. The guard creates exactly a rank-one second-moment correction, whereas the old independent prime-index banks have no common quadratic lane. This is a literal relational information bridge to the tournament/Gram program and to the natural halves/evens/odds split, with a sharp separation between marginal and simultaneous behavior.

Example N=24: h=3 (2,3,5), l=2 (7,11). The high-count law at 0,1,2,3 is (9,3,3,1)/16; the two low returns remain independent fair bits. All five are irreducible with density 1/64.

All densities here concern a fixed finite N and good primes tending to infinity, not uniform simultaneous density for a growing radical bank. Burns's original infinite constant is not evaluated; the result supplies the precise finite arithmetic carrier for simultaneous dyadic comparison.
