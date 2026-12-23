# Large global determinant leaves a finite square-Smith residual: actual invariant factors

Cycle 119/223 · 000104 (manifest only; independent global arithmetic probability). This strengthens the global width-one named geometric factor result, which is *not* itself a statement about invariant factors.

Let c≥1,n≥2, local partitions λ_p independent with rectangular Smith(n,n+c) laws. Their global size D=∏p^{|λ_p|} is almost surely finite. Remove the largest cyclic invariant factor globally, i.e. remove the first row from every local partition to form an actual finite residual group R. Condition on D>X. Then as X→∞:
1. the full finite-prime joint partition law converges in TV to independent **square** Smith(n,n) laws, regardless of c;
2. the residual R converges in TV to the finite group assembled by removing the top row at each prime from those square laws;
3. jointly, D/X has Pareto(c) limit independent of R;
4. at n=2, R is cyclic of order Z_4, exactly P(|R|=m)=1/(ζ(4)m^4) in the limit; at every n≥2 the smallest actual invariant factor tends to Z_(n²).

The limiting residual is not the width-one zeta-integer product in pass 101: that product uses named geometric summands, whereas this result uses the true Smith rows.

## Proof, finite prime marks
Fix a finite prime set P; write A=∏_{p∈P} p^{|λ_p|}, B=D/A independently. The global geometric law decomposes B into independent integer zeta laws restricted to integers coprime to P. For a>1, the restricted Z_a mass is proportional to m^(−a) on gcd(m,∏P)=1; elementary inclusion–exclusion of the finitely many divisors yields tail C_(a,P)z^(1−a)+O_(a,P)(z^(−a)). Repeating the proof of 101 for these restricted factors gives P(B>z)∼K_P z^(−c), K_P>0. All their higher factors have the required c-th moments. For domination, B is stochastically at most D, so P(B>z)≤C z^(−c) for all z>0. Also E A^c is finite because each first local geometric exponent is c+1. Thus dominated convergence in the countable finite-prime partition space gives TV convergence of the tilted joint probability proportional to A^c. Each prime law is multiplied by p^(c|λ|); the exact partition weights from 096 then cancel the c|λ| term and normalize to the square law. Replacing X by yX for y≥1 multiplies the limiting joint probabilities by y^(−c), giving the independent overshoot assertion for finite marks.

## Tightness of the true residual
For any prime p the event E_p={λ_{p,2}>0} says rank defect mod p is at least two. Conditional on D>X,
 P(E_p|D>X) ≤ C' E[p^(c|λ_p|) 1_(E_p)].
This follows by bounding the outside-prime tail by the total-size tail, and using the positive leading constant for P(D>X). Here C' is independent of p. The expectation after normalizing is exactly its square-law probability, multiplied by
 M_p=∏_{j=1}^n(1−p^(−c−j))/(1−p^(−j)) ≤∏_{j≥1}(1−2^(−j))^(-1).
The square rank defect≥2 probability is O(p^(−4)) uniformly in rank. Indeed expected number of two-dimensional subspaces in the kernel is Gaussian(n,2)_p·p^(−2n)≤constant·p^(−4), and any such defect contains one. Hence ∑_{p>Y}P(E_p|D>X)=O(Y^(−3)) uniformly over X≥2 (with a fixed n,c constant), and the same for the limiting independent square register. This is tightness of the full residual in prime space, not just a finite-dimensional result. TV convergence follows by truncating to p≤Y then sending Y→∞. The overshoot assertion extends by the same truncation and applies to bounded functions of R and threshold events D/X>y.

## Genuine smallest invariant factor
Under the square law, λ_{p,n}≥k iff every n×n entry is divisible by p^k, probability p^(−n²k). These marks are independent over p, giving Z_(n²) exactly. At n=2, this is the only residual row, hence the entire residual is cyclic of order Z_4. As a concrete contrast, the geometric named width-one factor for n=2 has order Z_2; the actual minor-gcd residual has order Z_4.

## Transfer to actual integer matrices, in iterated limits
Wang and Stanley, [The Smith normal form distribution of a random integer matrix](https://arxiv.org/abs/1506.00160), establish existence of the integer-box Smith density and its product of local densities. For fixed n,c≥1 these product probabilities sum to one by the summability of nontrivial primes already shown. Thus countable-space convergence is TV, and for fixed X with positive limiting event probability, the above conditional result passes to random integer matrices with entries uniform in [−H,H] by taking H→∞ first, then X→∞. No joint moving X(H) rate is inferred from the density theorem. A genuinely uniform integer height version is a further target.

Three historical roots: [equivariant Smith and deep composition seam](https://github.com/eliottcassidy2000/math/commit/d1be2b0fa6bcf4e7993377a0b128a6a5714a91c5), [physical primitive bank with no unit minor](https://github.com/eliottcassidy2000/math/commit/e518e2d3695a0e7a28d5a9e6c66d6a6e14f8a660), [sparse Fermat saturation quotient](https://github.com/eliottcassidy2000/math/commit/f4c87d87159cae8b484570127d86617f651e85ac). Peer fifth-shore local incidence budgets motivate preserving the actual cyclic invariant factors instead of conflating two named partitions. This is a genuine arithmetic distributional transfer; absolute shtuka global section estimates remain different.
