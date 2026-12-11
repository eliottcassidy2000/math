# A growing-depth bound with the correct exponential base on arithmetic levels

The [fixed-depth rare law](kaczynski_golden_arithmetic_all_fixed_storage_depths_20261211.md) has scale (θ/M)^b when b pieces are retained per color. On actual golden levels with the original marked sampling parameter θ fixed, this is a **uniform upper bound even for growing b**: for all X≥2, all M≥1 and all integers b≥1,
  E D_b ≤ C_θ (θ/M)^b.
Moreover if B_r is the sum of the minima over all unordered r-subsets of prime-power log weights before hashing, then
  0 ≤ M^b E[B_{b+1}/M^b−D_b] ≤ C_θ b θ^(b+1)/M.
Equivalently the first-order bill E B_{b+1} is an approximation to M^b E D_b with error O_θ(b θ^(b+1)/M). This is a bound and an additive expansion, not a uniform lower asymptotic when b grows with X.

The point is to keep the split-prime density 1/2 instead of using all primes in the domination argument. Uniform Mertens in the two split residue classes gives a constant C for which
 Σ_(split p^e≤Y, e log p/log Y≥v) p^(−e) ≤ (1/2)log(1/v)+C
for all Y≥2 and 0<v≤1. The terms with e≥2 have bounded total reciprocal weight and only change C. Use Y as a cutoff and temporarily use weight e log p/log Y on every integer d≤Y. The unnormalized weighted r-th factorial moment of the number of weights ≥v is at most
 C_θ Y(1+log Y)^(θ−1) · (2θ)^r/r! · [(1/2)log(1/v)+C]^r.
Indeed divide by the prescribed powers; each division costs at most 2θ, and the cumulative upper bound for the remaining integer holds uniformly. Unordered r-tuples pay r!, and dropping distinctness for the majorant only increases it. Integrating from v=0 to 1 now costs at most (1/2)^r e^(2C) r!, by the substitution t=log(1/v). The two powers of 2 cancel and the factorial cancels exactly, leaving C_θ θ^r Y(1+log Y)^(θ−1).

To restore the log d denominator, start with X and partition d>1 into ranges (√Y,Y] along Y=X,X^(1/2),X^(1/4),… until Y<2. Within each range the minimum weight increases by at most a factor two. Sum the unnormalized bounds for these cutoffs and divide by A_Σ(X). The total of Y(1+log Y)^(θ−1) along those cutoffs is bounded by a fixed multiple of its first term (Y≤√X on every later range and there are O(1+log log X) ranges). Thus E B_r≤C_θ θ^r uniformly in r,X. Absorb the extra factor θ in C_θ to obtain the claimed estimates from the deterministic consecutive-order bill bounds and collision probabilities M^(1−r).

For comparison, the arithmetic limiting mean coefficient for each fixed b divided by θ^b is
 (1/b!)∫₀^∞ e^(−z)E₁(z)^b dz
 = e^(−γ)+e^(−2γ)/2^(b+1)+O(3^(−b)).
Indeed after substituting u=E₁(z) the integral has density E₁^−1(u) du, expand E₁^−1(u)=e^(−γ−u)+e^(−2γ−2u)+O(e^(−3u)), and integrate the individual gamma moments; the bounded interval of u contributes superexponentially little. This verifies the correct exponential base in the uniform finite-level bound, while the order of limits for a matching lower coefficient remains open.
