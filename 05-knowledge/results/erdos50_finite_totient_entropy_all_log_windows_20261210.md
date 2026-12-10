# Finite-integer totient entropy retains its exact constant on every log-power window

This answers the near-resolution question left by [Weil's exact real-order spectrum](https://github.com/eliottcassidy2000/math/commit/98fdbef9598911468b382150f629fe160ccb81c1), using a different side of the [multi-prime spacing argument](https://github.com/eliottcassidy2000/math/commit/f3e0815c89b6d1be8b9395e6b609ce06b9de772e). For the **unmarked scalar** totient reading W(n)=−log(φ(n)/n), set
$$
 A_{X,h}(n)=\#\{m\le X:|W(m)-W(n)|\le h\}.
$$
Here X may be taken integer. For **every fixed A≥0**, uniformly for 0≤h≤X⁻²(log X)^A:
- The laws of A_{X,h}(U_X) and A_{X,0}(U_X) differ by o(1) in total variation for U_X uniform through X.
- For each 0≤q≤1, X⁻¹Σ_(n≤X) A_{X,h}(n)^(q−1)→K_q(∅), the same constant as at exact resolution. For q=0 this is the inverse-neighborhood-mass effective count, not a new definition of the number of distinct exact readings.
- The local Shannon functional log X−X⁻¹Σ log A_{X,h}(n) equals **log X−L_∅+o(1)**, with Weil's exact entropy constant. The actual Shannon entropy after binning readings into **any** partition of cells of diameter ≤h has the same asymptotic, irrespective of bin alignment.

The key is that at these radii **almost every integer has no neighbor of a different radical**, even though high positive collision moments can already be sensitive to exceptional cells. This is a finite-integer unmarked result, not a separation statement for arbitrary real marks or a finite-slope result for the limiting law.

## Build one common divisibility tag for most radicals

Take a fixed finite set of primes S, chosen in terms of A so large that
$$
 \frac12\sum_{\ell\in S}\frac{\log\ell}{\ell-1}>A+1.
$$
Such a set exists by the divergence of the prime reciprocal sum. For each ℓ let ω_ℓ(r) count prime factors p of r with p≡1 (mod ℓ). Call r typical when for each ℓ in S,
$$
 \omega_\ell(r)\ge j_\ell=\left\lfloor\frac{\log\log X}{2(\ell-1)}\right\rfloor .
$$
Then its φ-value is divisible by the same D=∏_(ℓ∈S)ℓ^j_ℓ, and D>(log X)^(A+1) for large X (the strict inequality in the choice of bank absorbs the bounded floor costs).

There are O(X(log X)^(-δ)) atypical radicals for some fixed δ>0 depending on A. For a specified ℓ apply the elementary [bounded multiplicative mean estimate](https://github.com/eliottcassidy2000/math/commit/f3e0815c89b6d1be8b9395e6b609ce06b9de772e) to g(n)=2^(-ω_ℓ(rad(n))). Its prime averages equal (1−1/[2(ℓ−1)]+o(1))loglog X by the harmonic prime count in the class 1 mod ℓ. Hence the mean of g over integers ≤X is O((log X)^(-1/[2(ℓ−1)]+o(1))). Markov for g≥2^(-j_ℓ) gives a loss exponent (1−log 2)/[2(ℓ−1)] before the o(1). Summing over the fixed bank proves the bound, including after restriction to squarefree n=r. Equivalently use the classical [Shiu multiplicative upper bound](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=1).

Two distinct typical radicals cannot have W-distance ≤2h: their fraction cross-determinant is a nonzero multiple of D, so fraction-spacing is ≥D/X², also a lower bound for log-reading spacing. Here the distinctness of the fractions follows from taking the largest prime in the symmetric difference. Thus each atypical radical can have **at most one typical radical** within distance h, since any two of those would be within 2h of each other. Every radical with a different-radical neighbor is either atypical or one of these assigned typical neighbors. There are O(X(log X)^(-δ)) affected radicals in total. With m_r=#{n≤X:rad(n)=r}, Cauchy and the uniform fixed moment bound Σ m_r²=O(X) give O(X(log X)^(-δ/2)) affected integers. This proves the claimed coupling of multiplicity laws. It also proves the q≤1 result because the observables A^(q−1) lie in [0,1] and agree off the affected integers.

## Shannon needs one extra truncation

The log observable is not bounded independently of X. Call a radical heavy if m_r>(log X)², and flag any radical within distance h of a heavy one (including the heavy ones). Ordinary fraction spacing ≥X⁻² gives at most O(1+(log X)^A) flagged radicals per heavy radical. By the [fixed exact-radical moments](https://github.com/eliottcassidy2000/math/commit/a942a7e8d07491e7ad4467134c1ec479c1706985), the number of heavy radicals is O_j(X(log X)^(-2j)) for every fixed integer j≥2. With j sufficiently large, Cauchy therefore bounds the total multiplicity on flagged radicals by O(X(log X)^(-2)), even after this neighborhood enlargement. Their log loss is at most log X each, giving o(1) in the normalized average.

At an unflagged radical every contributor to A_{X,h} has multiplicity ≤(log X)², and the same ordinary spacing gives A_{X,h}≪(1+(log X)^A)(log X)². Its log loss relative to the exact multiplicity is O_A(loglog X), and it is zero outside the affected radicals. The affected mass bound now gives o(1) normalized log loss. If the reading is binned into any cells of diameter ≤h, the bin multiplicity for each n is between its exact multiplicity and A_{X,h}(n), so the identical entropy conclusion follows by monotonicity of the average log multiplicity.

This proof uses a **single large shared divisor for typical spacing**, rather than attempting to pick a minimum at each valuation across rare high-mass cells. It deliberately stops at q≤1; at q>1, a vanishing affected mass alone does not give moment stability.

## Archive prompts

- [The exact black-defect layer](https://github.com/eliottcassidy2000/math/commit/663307ce2b9614f6ee99a0b87ea213c11cb8d42d) suggested bounding the exceptional set itself rather than a maximum degree on the entire board.
- [Vitali-style Pollock patches](https://github.com/eliottcassidy2000/math/commit/3bdea23146d234ad839543412b7b75ee1eea141e) suggested overlap control by one allowed neighbor, not disjointness of all possible windows.
- [Cubic norm and augmentation replay](https://github.com/eliottcassidy2000/math/commit/77c37ff93567b629d1400fba643ffcaa49a7d28b) suggested certifying many congruence channels in one common divisor before using it as an exact separation test.
