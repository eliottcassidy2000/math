# Composite Pollock singleton windows are governed by the radical

**Status:** PROVED for local congruence patterns; FINITE-EXACT control at a nonsquarefree modulus. No integer representation assertion.

For the singleton T(x)=(x³−x)/6, fix an integer modulus M≥1 and a bank of at most k shifts. At each p|M with p≥5 prescribe any local hit/miss pattern for the translated singleton images modulo the full p-power. Local prescriptions may differ with the prime. Put R=∏_(p|M, p≥5) p. Then the indicator for simultaneous local success has period R, and its exact mean is the product D=∏_(p|R) d_p of the actual local means. Contradictory marks on shifts equal mod p, or any other locally impossible pattern, simply give D=0 and no matches. If D>0, for any interval of H consecutive integers the relative discrepancy from H D satisfies
```
|count − H D| / D
 ≪ Σ_(d|R, d>1) d log(2d) ∏_(p|d) ε_p,
 ε_p = max_(b≠0)|E_(x mod p) f_p(x)e_p(−bx)| / d_p.
```
Here f_p is the actual local indicator, including branch values. For fixed k this bound is O_(k,η)(R^(1/2+η)) for every η>0. In particular the uniform relative error tends to zero when H≥R^(1/2+δ) for a fixed δ>0 and R→∞. The depth of the prime powers is immaterial. If R=1 there is no discrepancy.

## Why the period is only the radical

For p≥5 every attained value of T mod p has a simple solution. A double root of x³−x−6t has the distinct third root −2x, which is simple, and a triple root would contradict the linear coefficient −1. Hensel lifting then gives all p-adic lifts of every attained residue. Thus both the hit and miss tests stabilize at depth one. At p=2 the even branch T(2u)=u(4u²−1)/3 is onto by the unit derivative, and at p=3 the equation x³−x=6t lifts by its unit derivative from any root mod 3. Those primes impose no condition on singleton hits; if a local miss there is prescribed it is impossible. Chinese remaindering the input x gives the corresponding assertion for the image modulo M.

## Charge frequencies by the primes they actually use

For one prime, ε_p≤1 trivially. Collapse duplicate local shifts with the same prescribed mark. For all sufficiently large p depending only on k, the [weighted character estimate](pollock_singleton_character_weighted_short_windows_weil_20261210.md) implies ε_p≪_k p^−1/2: the nonzero Fourier coefficients have the square-root bound and d_p is bounded below by half the expected pattern mass, at least 3^−k/2. The finitely many smaller primes are allowed exact masks; after enlarging the constant the same estimate holds. This step does not replace a local obstruction by the product model.

Expand ∏f_p in normalized Fourier coefficients on Z/R. For an additive frequency of exact conductor d|R the CRT factorization has zero frequency on the primes outside d. The corresponding coefficient is bounded by D∏_(p|d) ε_p. The sum of absolute interval exponential sums over primitive nonzero frequencies mod d is O(d log(2d)) by the [geometric-series completion bound](https://www.numdam.org/article/AIF_2017__67_1_423_0.pdf#page=3); this bound also holds when H>d, since full periods contribute zero. This proves the displayed discrepancy. Its sum is at most
```
O(log(2R) ∏_(p|R)(1+C_k√p)).
```
For any fixed η>0 the factor left after taking out √R is O_(k,η)(R^η), absorbing the logarithm (first assign a smaller exponent per sufficiently large prime, and absorb the finitely many smaller primes into the constant). The main term needs the exact D; no product of separately delivered integer witness counts is assumed.

Finite check: M=44,100=2²3²5²7². Enumerating T(x) through a full input period 6M gives exactly 18,900 residues, all precisely those pulled back from T(F₅)×T(F₇), with 3 and 5 residues respectively. Two simultaneous positive shifts (0,1), (0,5), (0,35) have respectively 6,9,15 matches per 35, illustrating that equal local shift residues should be collapsed, not counted as independent. The [fixed-residue-class integer Pollock result](https://github.com/eliottcassidy2000/math/commit/c034bef86154072f2f9669b21fe18e4921f577c3) proves something different: this calculation alone does not secure positive-index integer representations inside any of the counted congruence classes.
