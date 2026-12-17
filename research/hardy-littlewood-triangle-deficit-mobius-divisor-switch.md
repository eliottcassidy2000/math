# The twin-prime triangle deficit is exactly a large-divisor Möbius correlation problem

[Neményi's unmarked triangle board](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) makes the Hardy–Littlewood asymptotic equivalent to a subquadratic deficit. The divisor switch below evaluates **all small divisors unconditionally**, including the full singular series, and leaves one explicit long-divisor correlation, of a different form from the prime-pair count. It also gives a precise sufficient generalization of the open shifted-Möbius estimate.

Fix an even positive shift h (h=2 for the requested board). Choose a fixed B large enough for Bombieri–Vinogradov and write D=floor(sqrt(X)/(log X)^B). Set

    R_h(X) = Σ_(k≤X/D, (k,h)=1) Σ_(D<m≤X/k, (m,h)=1)
                μ(m) log(m) Λ(km+h).

Then, unconditionally,

    Σ_(n≤X) Λ(n)Λ(n+h) = S(h) X − R_h(X) + o_h(X).

Consequently the h=2 unweighted board satisfies Δ=o(N²) **iff R_2(X)=o(X)**. More weakly, limsup R_2(X)/X<S(2) would already give infinitely many twin primes, indeed a positive proportion of the conjectured count up to every large X. This does not estimate R_2.

## Evaluate the small side, switch the large side

Use the exact identity Λ(n)=−Σ_(d|n) μ(d) log d. Split at D. In the long part write n=km and d=m; after ignoring terms with gcd(km,h)>1, this is precisely −R_h. The discarded terms have km+h=p^a for some p|h. There are O_h(log X) such integers; even allowing all their divisors and both logarithms gives O_(h,ε)(X^ε log³X), hence o(X). The same argument discards the noncoprime small-divisor rows.

The short part is

    −Σ_(d≤D,(d,h)=1) μ(d) log d · (ψ(X+h;d,h)−ψ(h;d,h)).

The classical [Bombieri–Vinogradov theorem](https://kskedlaya.org/18.785/bombieri.pdf) bounds the sum of progression errors strongly enough to absorb the log d weight; take the theorem's exponent greater than two. The fixed lower endpoint costs O_h(D log D). Thus the short part is −X Σ_(d≤D,(d,h)=1) μ(d)log d/φ(d)+o_h(X).

To identify the constant, write

    F_h(s) = Σ_((d,h)=1) μ(d)/(φ(d)d^s) = ζ(1+s)^(-1) H_h(s)
    H_h(s) = ∏_(p|h) (1−p^(−1−s))^(-1)
             · ∏_(p∤h) (1−p^(−s)/(p−1))/(1−p^(−1−s)).

The H_h Euler product has absolutely convergent Dirichlet series in a strip across zero: the infinite factors differ from 1 by O(p^(−2+δ)) for Re s≥−δ with 0<δ<1. The finite factors require no convergence tradeoff. Its value at zero is the standard Hardy–Littlewood S(h), and F_h'(0)=H_h(0) since ζ(1+s)^(-1) has a simple zero with derivative one. To justify the unweighted cutoff for the derivative, convolve H_h's absolutely summable coefficients (with their logarithms) with μ(n)/n. The classical zero-free-region Möbius estimate gives convergent sums Σμ(n)/n=0 and Σμ(n)log(n)/n=−1. Boundedness of their partial sums gives dominated convergence after convolution. Hence the ordinary partial sum −Σ μ(d)log d/φ(d) tends to S(h), not merely a formal Euler-product or Abel value.

Prime powers of exponent greater than one cost O_h(sqrt(X) log³X) in the original correlation, and partial summation converts X-accuracy at von Mangoldt scale into o(X/log²X) in the unweighted twin count and back. This is exactly the normalization used in the triangle board.

## A concrete open estimate that suffices

A natural stronger problem on a prime-weighted Möbius tape is the following uniform logarithmic cancellation, for some ε>0:

    Σ_(m≤U,(m,h)=1) μ(m) Λ(km+h) ≪_h U/(log X)^(2+ε)
    uniformly for k≤X/D, (k,h)=1 and D≤U≤X/k.

Partial summation of log m and Σ_(k≤X/D) 1/k ≪ log X give R_h(X) ≪ X/(log X)^ε. The stronger assumption is **not** necessary and does not follow from fixed-k cancellation alone: the moving range of k and the harmonic accumulation both matter. At k=1 the predicted correlation is the classical shifted-prime Möbius cancellation problem (the displayed rate is stronger than just o(U)). [Teräväinen's averaged theorem](https://arxiv.org/abs/2009.08969) averages in the shift; that does not supply this fixed-shift, moving-dilation estimate. Thus there is no deduction from that theorem or from Dirichlet GRH.

## Archive transfers

- [Aliquot twin-prime square](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/twin_prime_aliquot_square_tournament_20261208/README.md) exposes the actual extra divisors on a failed twin rail. The switch above similarly keeps a complementary divisor and its sign, not just a residue record.
- [Opposite complement scales under uniform tuple laws](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/erdos32_uniform_hardy_littlewood_tuple_models_erdos_20261211.md) separates averages with different quantifiers. Here a fixed shift cannot be silently replaced by averaging the shift or fixing one dilation.
- [Unequal critical heights in doubled triangles](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/hardy_doubled_triangle_unequal_lower_height_generators_20261212.md) isolates the lower-height comparison after an exact elimination. Here the divisor switch leaves a marked comparison carrying the missing cancellation, not another positivity assertion.

This is an exact reduction plus an unconditional evaluation of one half, not a proof of the open Möbius estimate or of the Hardy–Littlewood triangle-deficit bound.
