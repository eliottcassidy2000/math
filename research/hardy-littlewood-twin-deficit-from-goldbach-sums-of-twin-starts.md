# A Goldbach-type route to the Hardy–Littlewood twin deficit

Instead of the [difference between two marked twin starts](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md), observe their **sum**. A Goldbach-type four-prime conjecture at almost all admissible sums suffices. More economically, **one cumulative Goldbach sum with a triangular cutoff is equivalent to the twin main term**, even for arbitrary nonnegative counting measures. An additive cutoff on the sum, unlike a rectangular cutoff on the two starts, needs an inverse. Positivity makes the square root of the Laplace transform unambiguous.

Let (a(p)) be 1 if p,p+2 are prime and 0 otherwise. Put
```
R(N) = ∑_{p+q=N} a(p)a(q)             (ordered)
B(X) = ∑_{N≤X} R(N)
A(X) = ∑_{p≤X} a(p),        s₂ = 2 C₂.
```
Then (A(X)\sim s_2 X/\log²X) if and only if (B(X)\sim (s_2²/2)X²/\log^4X). In particular, this route does not presume the usual Goldbach conjecture concerns twin starts; it does not. The input is a four-prime condition, not the existence of an ordinary Goldbach decomposition.

## Why the averaged Goldbach estimate recovers twins

For (L(s)=\sum_p a(p)e^{-sp}), absolute convergence and nonnegativity give
```
L(s)² = ∑_N R(N) exp(−sN) = s∫₀^∞ exp(−su) B(u) du.
```
The displayed asymptotic for B gives (L(s)^2\sim s_2²s^{-2}/\log^4(1/s)) by integration, with factor 2 from ∫v²e^(−v)dv. One can justify the change of scale by splitting at v=s^(1/2) and v=s^(−1/2): the very small portion is negligible by B(u)=O(1+u²), the very large portion is exponentially small, and on the middle range the normalized integrand is dominated by a constant times (v^2e^{-v}). Thus (L(s)\sim s_2/[s\log²(1/s)]).

For an elementary inverse, push the positive measure with mass ((\log²X/X)a(p)e^{-p/X}) at p/X to [0,1] by the map (y=e^{-p/X}). Its k-th moment tends to (s_2/(k+1)) for each k≥0 by the formula for L at s=(k+1)/X. The total masses are bounded, so polynomial approximation gives weak convergence to uniform Lebesgue measure with mass (s_2). Test against (y^{-1}1_{[e^{-1},1]}(y)), bounded on that interval and with discontinuity only on a set of limiting mass zero, to get (A(X)\log²X/X\to s_2). Conversely the normalized positive counting measures of twin starts on [0,X] converge to (s_2) times uniform measure if the twin asymptotic holds. Their product converges on the triangle p/X+q/X≤1, whose area is 1/2 and whose boundary has zero limiting mass. That gives the stated asymptotic for B.

## An explicit open sufficient input at almost all sums

For each N let (S_G(N)) be the singular series for the four factors (p,p+2,N-p,N-p+2). Their divisibility conditions are the same as for the translates with shifts ({0,2,-N,-N-2}), hence (S_G(N)=S(N+2)) in the [parallel-pair notation](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md). The admissible sums are precisely (N\equiv4\pmod6). The following would suffice: for some (epsilon_X\to0), all such N≤X outside an exceptional set of size o(X) obey
```
|R(N) − S_G(N) N/log⁴N| ≤ ε_X X/log⁴X.
```
Nothing is required at particular exceptional sums, nor at the inadmissible sums. The latter contribute O(X) in total because one of the four primes must be 2 or 3. The Hardy–Littlewood archimedean integral on p+q=N has the same leading term N/log⁴N: fixed-proportion interior gives that term on letting the proportion tend to 1, and the endpoint fringes are negligible by splitting again at √N.

For N≥√X the usual Selberg upper-bound sieve gives (R(N)\ll S_G(N)N/\log^4N+1), uniformly. The proof of the [prime tuple upper bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA), Lemma 2.3, uses congruences for the products and applies here to absolute values: negative signs do not change the excluded residue classes, and occurrences where any prime absolute value is below the sifting threshold are bounded by four times that threshold. For N<√X use the trivial bound R(N)≤N, whose sum is O(X). The moments of (S_G(N)=S(N+2)) and its mean (s_2²) follow from the parallel-pair result. Thus a discarded set of relative size δ contributes (O_r(δ^{1-1/r}X²/\log^4X)+O(X)) for any fixed r>1 (the same holds for the discarded predicted mass). Partial summation of the surviving predicted mass gives ((s_2²/2+o(1))X²/\log^4X). Apply the inverse above.

The exact factorization on the Laplace side does not prove the Goldbach-type input: both pairs are still constrained to have gap two. It says precisely what additive averaged estimate replaces the original triangle-deficit problem.
