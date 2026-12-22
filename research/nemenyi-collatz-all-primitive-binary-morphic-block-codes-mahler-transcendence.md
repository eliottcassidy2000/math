# All nonperiodic primitive binary morphic block encodings are excluded as rational signed Collatz parity
2026-12-22. Strengthens [the scalar equal-composition theorem](https://github.com/eliottcassidy2000/math/commit/d771126cf32a7808b79b6d25c6bfcbccf18631b5). This proof uses two-variable Mahler auxiliary polynomials and a toric specialization checked by reduction modulo a prime. It does NOT cover arbitrary larger hidden alphabets, arbitrary automatic words, or Collatz itself.

**Theorem.** Let w be a non-ultimately-periodic fixed point of a nonerasing primitive binary substitution μ (arbitrary lengths, not necessarily uniform). Let τ substitute a nonempty binary word for each of its two letters, allowing unequal lengths and unequal odd counts. If τ(w) is non-ultimately-periodic, the unique 2-adic seed having parity word τ(w) is transcendental over Q on both signed shortcut rails. The same holds for every finite tail. In particular NO nonperiodic primitive direct binary substitution fixed point, uniform or nonuniform at ANY image lengths, can be the parity tail of an actual positive integer orbit. If μ is L-uniform, the same argument needs no primitiveness provided its two nonnegative count-matrix eigenvalues satisfy λ=L>|η| (automatic for a nonperiodic two-letter prolongable uniform fixed point; the only |η|=L matrices give all-constant images or pure swap).

## 1. Actual signed inverse formula and two-variable prefix series
For a binary word b of length d, put β(b)=2^d/3^r with r the number of ones, and P(b)=Σ_{j:b_j=1}2^j/3^{number of ones through j}. For τ(c) let α_c=β(τ(c)), P_c=P(τ(c)). Each α_c is a positive rational of strictly positive 2-adic valuation. For the source word w write Z_n,R_n for zero and one counts before n and define
F_c(z_0,z_1)=Σ_{n:w_n=c} z_0^{Z_n} z_1^{R_n}.
These are formal integer series, exactly one monomial at each total degree across both. Put F=F_1. Telescoping gives (1−z_0)F_0+(1−z_1)F=1. Concatenating the signed inverse affine receipts (the finite terminal term tends to zero in Z₂) gives the exact seed
n=−σ[P_0 F_0(α)+P_1 F(α)]
=−σ[P_0/(1−α_0)+(P_1−P_0(1−α_1)/(1−α_0))F(α)].
The coefficient of F is nonzero: otherwise P_1/(1−α_1)=P_0/(1−α_0), the signed inverse seeds of the two purely periodic output words coincide. The inverse weighted series is injective on binary words in Z₂, since the first different bit makes a single contribution with minimal valuation. Thus the periodic repetitions coincide; their finite words commute and are powers of a common word (Euclidean cancellation), making τ(w) periodic. Contradiction. Therefore it suffices to prove F(α) transcendental.

F is transcendental over Q(z_0,z_1): an algebraic polynomial relation can be divided by the maximal common factor z_1−z_0 in its coefficients, then specialized at z_0=z_1=z to make a nonzero algebraic relation for Σ w_n z^n. This contradicts nonperiodicity and [Fatou's bounded-integer-coefficient theorem](https://arxiv.org/abs/0806.1563). A rational finite-alphabet series is ultimately periodic by the finite state of its coefficient recurrence.

## 2. Scalar multivariate Mahler equation and automatic regularity
Let M be the two-by-two substitution count matrix, rows indexed by source letters. Write Ω(z)_c=∏_j z_j^{M_cj}=m_c(z). In a source image μ(c), define R_c(z) as the sum over all positions of symbol 1 of the monomial of the zero/one counts strictly BEFORE that position. From w=μ(w),
F(z)=R_0(z)F_0(Ω(z))+R_1(z)F(Ω(z))
=A(z)+B(z)F(Ω(z)),
A=R_0/(1−m_0),
B=[R_1(1−m_0)−R_0(1−m_1)]/(1−m_0).

Take α_k=Ω^k(α). Its valuations are the vector M^k v_2(α), positive, and h(α_k)=O(λ^k) for Perron eigenvalue λ>1. λ>|η| where η is the second eigenvalue (M primitive).
There is NO singular step. Indeed R_c/(1−m_c) is the F_1 prefix series of μ(c)^∞, evaluated at the same point. These two periodic source words are distinct (otherwise μ(0),μ(1) commute, forcing w periodic). For any two variables of strictly positive 2-adic valuations the evaluation of F_1 for two different source words differs: before their first differing symbol the terms agree, at that symbol one series contributes a nonzero monomial, and all later terms have strictly higher valuation. So B(α_k)≠0 and the denominators 1−m_c do not vanish. If F(α) were algebraic, all F(α_k) would lie in a fixed number field K via the scalar recurrence, and h(F(α_k))=O(λ^k), by sum/product/quotient height bounds and summing h(α_j). All constants here are independent of the subsequent auxiliary degree.

## 3. The genuinely two-variable case: distinct leading weights or a smaller-eigenvalue separation
Choose integer D large. The (D+1)^3 monomials z_0^i z_1^j F^h, 0≤i,j,h≤D, are Q-linearly independent. Solve linear integer equations to choose a nonzero polynomial P_D with these degree bounds such that E=P_D(z,F(z)) has no monomial of total degree below N=floor(D^(3/2)). The number N(N+1)/2 of constraints is less than (D+1)^3. E is a nonzero formal integer series by transcendence of F.

Let v be the positive right Perron eigenvector. Valuations satisfy v_2(α_k)=c λ^k v+O(|η|^k) with c>0. The following establishes that E(α_k) is nonzero for all sufficiently large k and has valuation ≥c_* N λ^k for a positive constant c_* independent of D.

*Irrational slope v_1/v_0:* the minimal Perron weight m·v over monomials of E is attained at a unique integer exponent pair, since unequal pairs have unequal weight. For bounded total degree the unique minimal weight eventually strictly dominates in valuation. Arbitrarily high total degree cannot compete since both valuations ≥c_* λ^k. The leading coefficient has fixed valuation, so it gives the asserted nonzero estimate.

*Rational slope:* choose coprime positive integer v=(u_0,u_1); then λ is an integer, η also integer, and w_perp=(u_1,−u_0) is a left eigenvector of M with eigenvalue η (its annihilator of v is M-invariant). Thus α_k^w_perp=β^{η^k}, β=α^w_perp>0 rational. Suppose |η|≥2 and β≠1. Group the finitely many monomials of the least Perron weight. Their exponent differences are integer multiples of w_perp. Factoring out one of these monomials leaves a nonzero Laurent polynomial evaluated at β^{η^k}. The values β^{η^k} are distinct, so this polynomial is eventually nonzero; its rational logarithmic height is O_E(|η|^k), hence its 2-adic valuation in absolute value is O_E(|η|^k). The remaining monomials have strictly larger integer Perron weight. Since |η|<λ, they cannot cancel this leading group at large k. The same large-total-degree bound handles the infinite tail. Again E(α_k) is nonzero and has valuation≥c_*N λ^k (shrink c_* once using v>0).

If F(α) were algebraic, the height of E(α_k) is ≤D[h(α_{k,0})+h(α_{k,1})+h(F(α_k))]+O_D(1)≤C D λ^k+O_D(1). The product formula for K yields
ν₂ E(α_k) log 2 ≤[K:Q] h(E(α_k)).
Thus c_* N log2 ≤[K:Q] C D. Since N grows as D^(3/2), contradiction.

## 4. Toric residual case: η=0,±1 or β=1
This only remains for rational-slope v=(u_0,u_1) coprime positive integers. The values α_k^w_perp are now constant after k=1 or along one parity subsequence, so choose k0 and a step h=1 or2 such that they equal α_{k0}^w_perp for k=k0+jh. Write c_i=α_{k0,i}. The curve z↦(c_0 z^{u_0},c_1 z^{u_1}) contains every point of that subsequence with *rational* parameter z_k: the ratios r_i=α_{k,i}/c_i satisfy r_0^{u_1}=r_1^{u_0} and Bezout supplies z_k, with r_i=z_k^{u_i}. Its valuation is Θ(λ^k), logarithmic height O(λ^k).

Define the specialized series
f_c(z)=F(c_0 z^{u_0},c_1 z^{u_1}).
It is a power series with coefficients in Z[1/3]∩Z₂ (since c_i are powers of 2 and 3 with odd denominator). Its coefficient support consists exactly of the weighted prefix lengths at which source letter 1 occurs. Crucially it is a nonperiodic λ-AUTOMATIC support, even if the original substitution was nonuniform:

Expand each source c to u_c tagged positions (c,1),...,(c,u_c). Expanding the symbols of μ(c) gives λu_c positions by Mv=λv. Divide this expanded image into u_c successive chunks of length λ and use these as the images of the u_c tagged letters in a λ-uniform substitution. The expanded stream is its fixed point. The coding that is 1 precisely at the first tag of each source 1 gives the coefficient support of f_c. It is not ultimately periodic: gaps between consecutive support positions are u_1+u_0 times the number of intervening zeros (more explicitly gap=u_1+u_0·zero_run). Eventual periodicity of support makes this gap sequence periodic, which recovers an eventually periodic source w, since primitive w has infinitely many ones. Contradiction.

If f_c were algebraic over Q(z), choose a prime ℓ not dividing 6λ (and not annihilating all coefficients of a cleared primitive polynomial relation). Reduce the relation mod ℓ; all nonzero coefficients c_0^{Z}c_1^{R} remain nonzero. Christol's theorem makes its mod-ℓ coefficient sequence ℓ-automatic, hence its support ℓ-automatic. Cobham's theorem then forces the λ-automatic support ultimately periodic, as λ and ℓ are multiplicatively independent. Contradiction. For primary sources and context see [Adamczewski–Bell, A problem around Mahler functions](https://arxiv.org/abs/1303.2019), [their vanishing coefficient paper](https://arxiv.org/abs/1205.4091), and [Allouche–Shallit, Cobham's theorem](https://doi.org/10.1017/CBO9780511546563.012).

Thus f_c transcendental. Apply the one-variable auxiliary argument along z_k: (D+1)^2 monomials give a nonzero P_D(z,f_c(z)) of order at least (D+1)^2−1. Its coefficients are 2-adically integral. Evaluation at z_k gives valuation quadratic in D times λ^k, nonzero for large k by leading-term dominance. But f_c(z_k)=F(α_k), whose algebraic height is O(λ^k) under the standing contradiction hypothesis, so the product formula again gives only O(D λ^k). Impossible.

All Perron cases are covered. Hence F(α) transcendental, and so is n. Any finite tail with algebraic seed would give an algebraic full seed by the finitely many rational inverse branches, also impossible.

## Scope and conceptual connections
This removes the arbitrary image-length barrier for binary primitive source morphisms by preserving the actual two independent block products (or, in the toric case, the automatic zero pattern of the weighted specialization). It is independent of real height growth, odd frequency, initial squares or a finite stress-test. It does not identify an arbitrary automatic sequence as a binary morphic sequence: larger source alphabets require a matrix system and new functional-independence controls. No unconditional Collatz claim.

Three archive transfers:
- [Safe Mahler-code contraction](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) motivates keeping the actual inverse affine address; this proof uses a different literal Mahler equation.
- [Berggren irrational shell rotation](https://github.com/eliottcassidy2000/math/commit/e6342efa92fee2bba357147f17c5f2640ad6dbd5) is the weight-slope split analogue: irrational slope separates all monomials, while rational slope forces an integral toric register.
- [Blue-tiling Reed–Muller digit ladder](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) motivates preserving the coded support at every reduction, rather than the arithmetic coefficient magnitudes. The Christol-Cobham combination is the literal prime-by-prime support test.

The prior scalar proof is the special equal-composition case. This two-variable extension uses only a scalar affine value propagation (not multivariate Mahler independence theorems with unverified regular-point assumptions).
