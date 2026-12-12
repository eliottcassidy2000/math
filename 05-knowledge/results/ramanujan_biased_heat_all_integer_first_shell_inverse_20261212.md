# The first-shell inverse survives every integer bias

**Result.** Give the square-port row paired signs equal probabilities but increase the probability of a row inactive on both read coordinates. For every integer bias c≥2, the first unshifted heat shell still determines the growing lcm filter and all reduced signed conductor weights. The quadratic field of the bias may now lie *inside* the odd cyclotomic field; treating the two phase orbits separately is necessary for the proof. This is an independent-row ensemble statement, not a claim for uniformly sampled fully regular extensions.

## The weighted observer

On the two marked coordinates take step 0 with probability (c−1)/(c+1), and each step ±e₁, ±e₂ with probability 1/[2(c+1)]. One can realize these probabilities by independently choosing the three balanced-row types with masses (c−1,1,1)/(c+1), then a fair sign. The Fourier factor is F_c(x,y)=(c−1+cos(2πx)+cos(2πy))/(c+1). The original uniform three-type model is c=2.

Use the [kernel and sparse limit construction](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md). The singleton factor gives exp(−2π²τ|z|²/(c+1)). A growing d-family again filters to dℤ²: |F_c|=1 only if both cosines are 1, and the ordinary Gaussian envelope dominates the remaining frequencies. For G the growing lcm, the first shell has radius G² and four times the positive amplitude
```
A_c = ∏_(d,u) ((c+cos(2πu/d))/(c+1))^(w_(d,u)),
```
where d>1 is the reduced odd conductor, u is a unit up to sign and w is the fixed-block site weight after aggregation. Thus the only new question is multiplicative uniqueness. The [unbiased Lehmer inverse](https://github.com/eliottcassidy2000/math/blob/230a9649d24fe98c75bd501ce3d247e58c77da8e/05-knowledge/results/heraclitus_tournament_heat_first_shell_lehmer_inverse_20261212.md) and [Cauchy's elementary inverse](https://github.com/eliottcassidy2000/math/commit/c1245540a4bab6c155d0f02a2d90f581750c1e94) handle c=2.

## An elementary prime for each phase orbit

Write α=−c−√(c²−1) in the real quadratic field K. It is a norm-one integer unit and its conjugate is α⁻¹. For ζ=exp(2πiu/d),
```
(c+cos(2πu/d))/(c+1) = (ζ−α)(ζ−α⁻¹)/(2(c+1)ζ).
```
Any prime of odd residue characteristic dividing c+1 has α reducing to 1, so it is irrelevant for primitive orders d≥5. At characteristic 2 the trace −2c is even and the reduced order is likewise 1.

Let P be the largest prime of odd d≥5. The product of the rational norm contributions to Φ_d(α) from *nonprimitive* residue ideals is at most P². Indeed a contributing ideal over odd p has d=r p^j, with r the residue order; it is nonprimitive precisely when j≥1. At split or inert unramified p, r divides p−1 or p+1 respectively. At ramified p the reduction is ±1, so r=1 for the odd order in question. In all cases the odd r has no prime divisor ≥p, hence p=P. In the normalization v(p)=e≤2 the p-th power raises v(y−1) by e once (p−1)v(y−1)>e, by the binomial expansion. This applies to y=α^r at every odd unramified p and every ramified p≥5. For ramified p=3, a nonprimitive d≥5 is 3^j with j≥2; the first cubing raises v to at least 3 and all later cubings raise it by e=2. Taking the difference of valuations of α^(rp^j)−1 and α^(rp^(j−1))−1 gives exactly e in these cases; the other base-divisor terms vanish because their exponents do not contain r. Summing e f over primes above P gives the bound P².

If K is not contained in Q(ζ_d), the full Φ_d(α) has norm greater than |α|^φ(d)/e_E, where e_E is Euler's number. Indeed the Möbius product error in its log norm is bounded by 2Σ_(m≥1)−log(1−ρ^m)<2ρ/(1−ρ)^2≤1 for ρ=|α|⁻¹≤2−√3. This is >P²: for P≥5 use φ(d)≥P−1 and |α|≥2+√3, and check the increasing inequality starting at P=5; for P=3 use φ(d)≥6. A primitive prime exists and the Galois action over K is transitive on primitive phases at d.

If K is contained in Q(ζ_d), let Q_+,Q_- be the monic polynomials of the two orbits of primitive roots over K. The nontrivial conjugation of K exchanges the polynomials, and each has degree φ(d)/2. For either sign,
```
|N_(K/ℚ) Q_±(α)| = |Q_±(α)Q_∓(α⁻¹)|
                    ≥ [(|α|−1)(1−|α|⁻¹)]^(φ(d)/2)
                    = [2(c−1)]^(φ(d)/2).
```
The split case cannot occur at c=2 or 3: their fields are ramified at 2, unlike an odd cyclotomic field. For c≥4 this final bound is >P² (at P≥5, 6^((P−1)/2)>P²; for P=3 use φ(d)≥6). Since the two norms multiply to the full norm and are integers, either has nonprimitive contributions at most P². Thus **each phase orbit gets its own primitive ideal**. For example c=9 and d=5 have K=ℚ(√5). The two factors evaluated at α have absolute norm 305=5·61, and the split prime 61 gives order five. Using only the full norm does not on its own prove both orbit assertions.

## Isolation and the excluded boundary

Choose a maximal d≥5 among differing weights in a putative equality of amplitudes. Work in K joined with odd roots of unity for the common conductor lcm. Its automorphisms fixing K induce the full phase-orbit action at d, by restriction in a Galois extension; if K is in the larger field but not in Q(ζ_d), the action at d is still full. Choose the primitive ideal for the orbit of the desired phase and conjugate in that orbit until ζ_d^u reduces to α. Because residue characteristic p is prime to d and the order is d, the selected signed phase is the only one at d with nonzero valuation. Another contributing conductor must have prime-to-p part exactly d, so is a multiple of d. Maximality excludes it. The equality forces the desired weight difference to vanish. Descend through the finitely many d≥5. At d=3 the sole signed factor is (2c−1)/(2c+2), a nontrivial positive rational, so its weight is also unique. The exact finite conductor search from the unbiased case extends: factor the numerator of the rational norm of A_c, discard denominator primes, and test odd divisors of p±1, plus 3. Nonnegative weights and integral factors away from the denominator prevent cancellation.

At c=1 multiplicative uniqueness itself fails: the two signed primitive fifth phases have product 1/16, and the sole third phase is 1/4. For growing G=3, nine fixed 5-blocks and three fixed 15-blocks have phase weights 45 and 45 at reduced conductor 5; ten fixed 9-blocks have weight 90 at reduced conductor 3. They give equal algebraic first-shell amplitudes at every matched phase. This is **not** an equality of complete curves. Moreover at c=1 the inactive step disappears, producing a parity obstruction at even moduli, so the c≥2 one-center local limit does not apply.

For bounded total fixed site weight B, the rational denominator is at most (2(c+1))^B and every real cyclotomic embedding of the amplitude lies in (0,1]. Thus the [real-field precision argument](https://github.com/eliottcassidy2000/math/blob/e1e748e90259e8b08ba28a765f30144e82681fec/05-knowledge/results/fermat_heat_inverse_elementary_prime_and_explicit_time_20261212.md) extends with separation at least (2(c+1))^(−B D) for real field degree D. It does not remove reduced-signature aliases already present before sampling.

## Sources and replay

The older [cubic depth tower](https://github.com/eliottcassidy2000/math/blob/88e05efe1afc7eb10297bc28e88240e198c3bacc/05-knowledge/results/cyclotomic_depth_towers_20261004.md) separates exact residue phases from field generation with a norm-compatible subfield factor. The transferable point here is that a norm does not select a marked branch: the two proper phase norms supply the missing information. The primary [Bilu–Hanrot–Voutier report, section 2](https://scispace.com/pdf/existence-of-primitive-divisors-of-lucas-and-lehmer-numbers-42oopgc0q5.pdf#page=14) uses the order/first-divisor criterion and a homogeneous cyclotomic factor. This special real quadratic family instead has a large elementary norm, even after splitting into phase orbits, so the general Lehmer theorem is not needed. No conclusion about Collatz or analytic descent follows. [Replay](https://github.com/eliottcassidy2000/math/blob/f8dad8bafad3b0ddf530982fa63a95cec03cbd65/05-knowledge/results/replays/biased_heat_cyclotomic_norms.mjs): 3,980 exact norm inequalities and the split residue witness.

## Two consequences with fixed bias

**One universal exact sample per bias.** Apply [Weil's modular argument](https://github.com/eliottcassidy2000/math/blob/59b7b1434b45a791b9f66b9523398967522a9c0a/research/tournament_heat_universal_exact_sample_and_clock_near_alias_20261212.md) at the nome s=exp(−2π²τ/(c+1)). The biased coefficients are still finite-period and algebraic, so the heat series is the same type of algebraic linear combination of residue-lattice weight-one theta components. The inverse above ensures that distinct reduced signatures have a nonzero theta difference. Thus every algebraic s in (0,1) separates them exactly; s=1/2 gives τ=(c+1)log(2)/(2π²). This compares signatures at a single fixed known bias; it is neither a stable numerical guarantee nor identification of an unknown bias.

**Mass without conductor extraction.** Normalize v₂(2)=1 at any prime above 2. For an odd primitive conductor d>1, the reduction of ζ keeps its exact order, so ζ+ζ⁻¹ cannot vanish there: that would imply ζ²=1 in the residue field. Therefore every numerator 2c+ζ+ζ⁻¹ is a 2-adic unit. Consequently v₂(A_c)=−v₂(2(c+1)) Σ w_(d,u), recovering the total visible fixed site weight directly. This extends [the uniform dyadic mass observation](https://github.com/eliottcassidy2000/math/blob/15daefb1e0e6b6e4523d725b19895288d887bc16/05-knowledge/results/heraclitus_heat_signature_phase_field_and_dyadic_mass_20261212.md).
