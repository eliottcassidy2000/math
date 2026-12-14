# The exact-contraction exponent at the log-log endpoint

[Gauss’s square-exception argument](https://github.com/eliottcassidy2000/math/commit/e420f3f8124bd02d2828c265c591c140658c3a2f) proves the growing row asymptotic for every fixed exponent below β=4/9−√3/(3π). [Parmenides’s quadratic envelope](https://github.com/eliottcassidy2000/abstract-structures/commit/f0c1ae9bc0755fedba4014961a474875b226eeb5) already uses L-values to avoid a fixed positive truncation exponent, but gives a smaller β. Combine the two with a thin-order count: there is an absolute C such that the whole bank
```
3 ≤ r ≡ 3 (mod 4),     r ≤ (log x)^β/(log log x)^C
```
has the expected normalized full row count, within relative O((log log x)^−1), outside a relative O((log log x)^−1) exceptional set of primes. We can increase C to get any fixed power-log-log accuracy and exceptional-set saving. This is unconditional for primes in any fixed reduced progression implying P≡1 mod4. It does not cover the pure endpoint without a log-log loss, or any individual exceptional input; [Erdős–Straus](https://www.erdosproblems.com/242) remains open.

## Large orders do not require an equidistribution theorem at the bottom of the prime window

Write L=log log x, y=(log x)^10, Z=x^(1/(200L)). Discard P≤Z and any P for which a prime y<q≤Z divides some X_r=(P+r)/4 twice. The latter loses relative O(R log x (1/y+Z/x)) across the bank, by counting integer residue classes; it is negligible. On the retained primes, each monitored factor of the normalized divisor Fourier coefficient contributes exactly f(χ(q)) when it divides X_r, where f(e^(it))=|1+2cos t|/3, and absolute contributions of all unmonitored factors are at most one.

Let f(e^(it))=sum c_k e^(ikt). The derivative is piecewise smooth with finite total variation (the sole corners are at the two zeros), so two integrations by parts, the second against the derivative's variation measure, give |c_k|≪(1+|k|)^−2. In particular the Fourier series is absolutely convergent and c_0=1/9+2√3/(3π).

For a nonreal power ψ=χ^k modulo r,
```
sum_(y<q≤Z) Re ψ(q)/q = O(log L)
```
uniformly. Here are the analytic details. The Euler product at σ=1+1/log Z, with the prime comparison by partial summation, gives sum_(q≤Z) Re ψ(q)/q=log|L(σ,ψ)|+O(1), as in the quadratic-envelope proof. The simple upper bound is O(log(2r)) for |L|. For the lower bound use [Mossinghoff–Starichkova–Trudgian](https://arxiv.org/abs/2107.09230), |L(1,ψ*)|≫1/log(2r) for the inducing nonreal primitive ψ*. The same bound up to a constant holds at σ: complete-period cancellation gives |L'(u,ψ*)|≪log²(2r) on 1≤u≤σ, by summing to the conductor and applying partial summation to the tail. Its product with σ−1 is negligible compared with 1/log(2r) here. Imprimitive Euler factors change the logarithm by O(1+sum_(q|r)1/q)=O(log L). Also removing q≤y costs O(log log y)=O(log L). This gives the displayed two-sided control; when ψ is real we do not invoke any lower bound on its L-value.

If χ has order m>L, its real powers (including principal powers) have indices satisfying m|2k. The sum of |c_k| over these positive or negative nonzero indices is O(m^−2). Bound each such prime harmonic sum trivially by O(L). The resulting contribution is O(L/m²)=O(1). The nonreal powers cost only O(log L) in total by absolute convergence. Thus
```
sum_(y<q≤Z) [1−f(χ(q))]/(q−1) ≥ (1−c_0)L−O(log L)
                                             = 2βL−O(log L).
```
Here sum 1/q=L−2log L+O(1) across this window. No prime in it divides r or the fixed progression modulus for all sufficiently large x.

## Orders up to L are still a thin family

For odd r let g_j(r) count the characters whose order divides j. This is multiplicative and g_j(p^a)=gcd(j,p−1)·p^min(a−1,v_p(j)). Its convolution with μ is nonnegative (each prime-power value is nondecreasing). Hence
```
sum_(r≤R, r odd) g_j(r)
 ≤ R exp( sum_(p≤R) gcd(j,p−1)/p + O(log(2j)) ).
```
Indeed for the Euler-product bound on sum (g_j*μ)(d)/d, powers a≥2 contribute only when p|j; each of the v_p(j) increments divided by p^a is ≤1. For the first-power term expand gcd(j,p−1)=sum_(d|j, d|p−1) φ(d). [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED), with partial summation above 2d and the at-most-one congruent prime up to 2d, gives φ(d)sum_(p≤R, p≡1 mod d)1/p≪1+log log R uniformly (d=1 is Mertens). Thus the exponent cost is O(τ(j)log L+log(2j)). Since τ(j)≤2√j, summing j≤L gives only R exp(O(√L log L))=exp((β+o(1))L) such characters across the bank.

For these characters use the original shorter prime window from Gauss, starting at exp((log x)^(1/20)), with the same Z. Siegel–Walfisz and the local root-of-unity average give mean loss at least (19/20)(1/3)L+o(L), uniformly in order. The elementary uniform loss 1/3 is exact in order two, and at all higher orders follows from mean square 1/3 by orthogonality. Since 19/60>β, the total expected Fourier mass from these characters is exponentially small in L.

## Convert harmonic losses into one good set

Apply [Gauss’s weighted Bonferroni/Bombieri–Vinogradov transfer](https://github.com/eliottcassidy2000/math/commit/e420f3f8124bd02d2828c265c591c140658c3a2f) to either prime window, with even degree 2 ceil(10L). Each retained subset is one squarefree CRT modulus, at most Z^degree times the fixed modulus, and its weight is in [0,1]. The independent-model remainder is at most ((1+o(1))L)^(degree+1)/(degree+1)!, since all weights are at most one. This and the Bombieri–Vinogradov error are O(exp(−2L)); the coefficient estimates apply to the average restricted to the retained primes, bounded above by averaging the nonnegative thinning products over all primes. Each large-order coefficient therefore has mean absolute value O(exp(−2βL)L^C0) for an absolute C0. Across O(R²) such characters this has total O(L^(C0−2C)). Take C>(C0+3)/2 and apply Markov at L^−1. Fourier inversion now gives, simultaneously for the stated bank,
```
# unordered rows = τ((P X_r)^2)/(2φ(r)) · (1+O(L^−1)).
```
Indeed P>r and the unit-group target −1 has no fixed points under divisor inversion; positivity of complementary divisors gives the actual Egyptian-fraction row. The same error bound holds for the normalized ordered divisor-ratio distribution against each reduced residue before dividing by two at −1.

## Three old draws, and exactly what transferred

* [March tournament Fourier decomposition](https://github.com/eliottcassidy2000/math/blob/c012f7dd948f5ddc83fa4775346e9e4ecd2b382f/04-computation/fourier_23_synthesis.py): organize characters by algebraic support before summing their costs. Here m|2k is the small support of the uncontrolled real-power terms; neither the tournament Fourier degrees nor their numeric values transfer.
* [August independent cubic CRT audit](https://github.com/eliottcassidy2000/math/blob/8c9d0202d24b718dfee468b3e9b7e2168ae3b155/01-canon/theorems/THM-3827-generic-fibre-genus-floor-for-nonlinear-cubic-plane-atlases.md): examine prime-power blocks on their own before multiplying. This suggested isolating the p|j correction in g_j(p^a), rather than bounding each entire character group by j^ω(r).
* [November common Kaprekar radices](https://github.com/eliottcassidy2000/math/blob/3644a7d0d47355c2e526cea2f65da14e79d0b99f/05-knowledge/results/chanpak_kaprekar_decimal_20261123/EVEN-BASES-THROUGH-16.md): an overlap constraint can set the common cost although individual charts differ. The simultaneous bank requires adding all errors before applying Markov; one separate density-one statement per row is insufficient.
