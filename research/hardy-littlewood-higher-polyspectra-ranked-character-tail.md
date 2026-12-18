# Best individual characters of the higher sieve polyspectra

The [forecast ranking law](https://github.com/eliottcassidy2000/math/blob/a92050c25091ea8ef64d5a868b1810180c87f3fd/research/five-phase-sieve-best-n-character-sharp-squared-tail.md) and the [higher moment denominator cutoff](https://github.com/eliottcassidy2000/math/blob/0c28b60e7a69e5008a76714022090cc4ab25ae1b/research/ramanujan-higher-sieve-polyspectra-reduced-denominator-tail.md) can be combined, but their dominant local sectors are different. Work with the same quadratic-digit and parallel-twin CRT forecasts, omitting the same finite primes as in those notes. Let r≥2 be fixed. Let b_n be the nonincreasing list of positive Fourier coefficients of the centered order-r lag surface, with multiplicity.

Set `g(x)=2|cos(πx)|` on the unit circle and `c_j=(g^{*j})(0)` (normalized circle convolution). With δ=1/2 for the quadratic model and δ=1 for twins, define

    κ_r = δ Σ_{j=2}^r binom(r,j) c_j.

There is a positive constant B (given below) for which

    b_n ~ B² (log n)^{2(κ_r−1)} / n².
    Σ_{n>N} b_n² ~ (B⁴/3) (log N)^{4(κ_r−1)} / N³.

By orthogonality this is the sharp squared Haar error of the best N-term Fourier approximation. The uniform error of retaining those N Fourier coefficients is asymptotic to `B² (log N)^{2(κ_r−1)}/N`: all omitted coefficients align at zero lags. The latter is an assertion about that truncation, not arbitrary uniform-norm approximants.

For r=3, c_2=2 and c_3=1+12/π². The squared-error log powers are therefore **10+24/π²** and **24+48/π²**. The square-root moment used to rank coefficients makes *every* nontrivial neutral sector contribute at the same order; retaining only pair sectors gives incorrect log powers. This is about sieve calibration, not errors in actual prime counts.

## Euler factor on the counting boundary

For complex s near 1/2 let `g_s(x)=(2+2cos(2πx))^s` (positive-base powers, and zero at the zero of the base) and `c_j(s)=g_s^{*j}(0)`. First allow globally trivial coordinates. Let F_r(s) be the Dirichlet transform that sums the s-th powers of the resulting coefficients. At an allowed prime p, a neutral tuple supported on exactly j named coordinates has total contribution
`p^{j−1−2js}(c_j(s)+O(1/p))` per choice of coordinates, uniformly on compact subsets of a small neighborhood of the boundary line. The proof is a mesh estimate in the j−1 independent local frequencies. In each one variable, the product integrand has bounded total variation uniformly in the other variables, since g_s does for Re s>0; dropping tuples with a zero coordinate loses O(1/p) of the normalized mesh sum. The local separation d in the cosine is a nonzero multiplier and just permutes the mesh and the neutrality constraint. The denominator p−2 in the original coefficients changes the parenthesis by O(1/p).

Write `w=s−1/2` and `u_j=1+2jw`. Thus the unrestricted transform factors as an analytic Euler remainder E_r(s) times

    Π_{j=2}^r ζ(u_j)^{δ binom(r,j)c_j(s)}
    
in the twin model, and the same product with each ζ(u_j) replaced by ζ(u_j)L(u_j,χ_4) in the quadratic model. The quadratic exponents use δ=1/2 because only split primes contribute. Remove the displayed linear Euler terms: the local errors are bounded by the mesh error and squares of the linear terms. They sum normally locally in Re s>1/2−ε for sufficiently small ε>0 depending on r. Finite excluded primes are absorbed in E_r. At the real point s=1/2 this remainder is positive. The classical zero-free line for ζ and the fixed nonprincipal Dirichlet L-function allows local branches across the rest of Re s=1/2.

With `η_j=δ binom(r,j)c_j(1/2)`, the singular expansion from the right is

    F_r(1/2+w) = A w^(−κ_r) [1+O(|w| log(1/|w|))],
    A = E_r(1/2) Π_{j=2}^r (2j)^(−η_j),

with an extra `L(1,χ_4)^κ_r` in A in the quadratic case. Centering deletes tuples with any globally trivial coordinate, by inclusion-exclusion of the lower transforms. It does not delete locally trivial coordinates. The pole exponent drops by at least one from r to r−1: the j=2 contribution alone drops by `2δ(r−1)≥1` and all others are nonnegative. For r=2 the deleted transform is just constant. Hence A and the displayed relative error persist for the centered transform.

## Ranking with a non-integer pole exponent

Write `α=1/2` and `λ_n=−log b_n`. The centered coefficients have λ_n>0. Denote their transform by F. When κ=κ_r=1 use F directly. Otherwise consider the transform with additional mass weight λ_n^(−(κ−1)), using

    G(s) = (1/Γ(κ−1)) ∫_0^∞ t^(κ−2) F(s+t) dt.

For Re s>α this represents the desired transform by the gamma integral. The integral of the leading term A(w+t)^(−κ) is `A/(Γ(κ)w)`, by the beta integral. Subtract this simple pole. Off w=0 the remainder has local analytic continuation across the counting boundary: split the t-integral at a small positive cutoff and use the local branches there. Near zero, within Re w≥0, use `|w+t|≥(t+|w|)/√2`; integrating the expansion error gives `O(1+log²(1/|w|))`. In the κ=1 case the direct error is no larger. These bounds give locally integrable boundary values, hence the local pseudofunction hypothesis of [Debruyne–Vindas's Wiener–Ikehara theorem](https://arxiv.org/abs/1604.05069).

It follows that the weighted count up to u is asymptotic to `A exp(αu)/(α Γ(κ))` (rescale the boundary abscissa to one). Partial summation recovers the unweighted count by multiplying this asymptotic by u^(κ−1). Invert the monotone count, including ties, to obtain the formula with `B=A 2^κ/Γ(κ)`. Summing b_n and b_n² gives the two tails.

## Third-order constant check

For 0≤x≤1/2, splitting the convolution integral where the translated cosine changes sign gives

    (g*g)(x) = 2(1−2x) cos(πx) + (4/π) sin(πx).

Integrating this against g on the centered period gives `c_3=1+12/π²`. At r=2 the lag coefficient is the square of the forecast coefficient, so the ranked law also reproduces the square of the earlier forecast ranking, including the change from N^(−1) to N^(−3) for squared tails.
