# Andrica: an explicit finite-band, one-sided real-zero certificate

A quantitative strengthening of Cauchy's four-box conditional argument and the FSZ route. It uses neither all zero heights nor absolute complex exponential-sum control; only the one sign actually needed at each frequency. The arithmetic condition remains unproved.

**Theorem (conditional full Andrica).** Assume RH. For each prime p≥4·10^18 set
```
x=p+√p, η=log(1+p^(−1/2)), L=log x,
U=√x/(10L), V=20√x L^(1/3),
g(u)=(sin(u/4)/(u/4))^4,
F_x(T)=Re Σ_{0<γ≤T} x^(iγ).
```
Assume ONLY for U<T<V with g'(ηT)≠0 the one-sided condition
```
−sign(g'(ηT)) F_x(T) ≤ T/10.
```
No imaginary-part restriction, no bound in the opposite real direction, and no bound at lower or higher zero heights (including the endpoints) is assumed. Then sqrt(p_next)−sqrt(p)<1 for every prime p. The lower finite range uses [Visser's verified record-gap prefix](https://arxiv.org/abs/1812.02762), which extends beyond 4·10^18. Thus an effective conjectural gate over a finite frequency bank for each p suffices to prove the WHOLE conjecture, not just an unspecified eventual tail.

## Explicit formula on the exact square-root interval

Let w be the convolution of four uniform probability densities on [−1/4,1/4], so it is symmetric, nonnegative, supported on [−1,1], vanishing at both endpoints, and has sup≤2. Its Fourier transform with convention exp(iuv) is g(u). Because x exp(−η)=p and x exp(η)=(√p+1)^2, the weighted sum
```
S=Σ_n Λ(n) n^(−1/2) w(log(n/x)/η)
```
has exactly the required Andrica open interval as support. The standard Mellin explicit formula (the same framework as [Carneiro–Milinovich–Soundararajan](https://arxiv.org/abs/1708.04122), section 5) gives under RH
```
S=η√x∫w(v)e^(ηv/2)dv − 2η Σ_{γ>0} Re(x^(iγ)) g(ηγ) − E_triv,
0≤E_triv≤η p^(−5/2)/(1−p^−2).
```
The trivial-zero bound follows by applying |v|≤1 inside every Mellin transform. The weight decays to fourth order in frequency, so sums converge absolutely. The pole term is at least η√x by symmetry and convexity, and .99≤η√x≤1.01 for this p range. If the interval contains no prime, each exponent k≥2 contributes at most one prime power: its k-th-root interval has length≤1 (for k=2 precisely 1; for k≥3 strictly less). Thus
```
S ≤ 2 (L+1)^2/(√p log 2) < .001
```
uniformly in the range. A positive lower bound much larger than .001 suffices.

## Why four boxes remove the Abel logarithm

Put f(v)=sinc(v)^4. Since g(u)=f(u/4),
```
C_g=∫_0^∞ u |g'(u)|du = 4∫_0^∞ v |f'(v)|dv < 4.5.
```
Indeed ∫ f = π/3; integrate by parts, adding twice the positive-derivative lobes after the first. At each rising lobe, maximum occurs at r_k>kπ with tan r_k=r_k, peak (1+r_k²)^−2. Its weighted rising integral ≤r_k/(1+r_k²)^2 < (kπ)^−3. Hence C_g≤4π/3+8ζ(3)/π³<4.5. The analogous tent (two boxes, sinc²) has infinite weighted derivative integral, because the secondary-lobe quantity is of harmonic order. This is an actual log-removal upgrade of a smoothing/partial-summation argument, not a new RH bound on phases.

In the middle bank Abel summation gives
```
Σ_{U<γ≤V} Re(x^(iγ))g(ηγ)
 = F_x(V)g(ηV)−F_x(U)g(ηU)−∫_U^V F_x(T)η g'(ηT)dT.
```
The assumed *directional* inequality bounds the last term from ABOVE by C_g/(10η); after multiplying by 2η, at most .9. Negative contributions help and never need testing. Endpoints are bounded using zero counts, not the hypothesis.

## Explicit finite-band error budget

From [Trudgian's explicit zero-count bound](https://arxiv.org/abs/1208.5846) and the Riemann–von Mangoldt formula, N(T)≤T log T/6 for T≥10^5: one has N(T)≤(T/(2π))log T+0.111logT+0.275loglogT+3.525, and the difference between 1/6 and 1/(2π) dominates the remaining terms at 10^5 and thereafter. Here L≥42, U≥10^5, log U≤L/2, log V≤.7L.

For the low bank plus the lower Abel boundary, multiplying by 2η, the cost is ≤4η N(U)≤4·1.01/(10L)·(L/2)/6 <.034.

For the high bank plus upper Abel boundary use g(u)≤256/u^4 and
```
Σ_{γ>V} γ^(−4) ≤4∫_V^∞ N(T)T^(−5)dT
 ≤ (4/6) V^(−3)(log V/3+1/9).
```
Adding the endpoint and multiplying by 2η bounds the cost by
```
(512/(6η³V³))[(7/3)log V+4/9]
 ≤ (512/(6·.99^3·20^3 L))[(7/3)·.7L+4/9] < .019.
```
Thus the nontrivial-zero error in the direction adverse to primes is <.9+.034+.019=.953. Trivial zeros are negligible (<.001), and the pole contribution exceeds .99. Therefore S>.036, incompatible with the prime-power-only bound .001. This proves strict Andrica for all primes p≥4·10^18; the cited finite prefix closes the rest. All constants deliberately have slack.

## Conditional scope and finite reads

The gate is a localized weakening of uniform o(T) zero cancellation in [Ford–Soundararajan–Zaharescu](https://arxiv.org/abs/0805.2745), not a consequence of RH. The phase bank is only T in [√x/(10 log x),20√x(log x)^(1/3)], rather than all positive T; the bound uses merely the side of the real part dictated by the derivative of the kernel. The endpoints, actual prime-power correction, and published finite prefix are charged explicitly. For any fixed p and verified list of zeros up to V, the hypothesis is finite: split between consecutive ordinates and derivative-sign changes. On each resulting interval F_x is constant and the right side T/10 increasing; only its left endpoint matters (both one-sided limits at a boundary if needed). In comparison with the fourth-moment and ternary correlated-deficit routes, this tests the actual named Fourier phase, not a marginal bulk variance.

## Archive links
- [Two-gap moving-average alternating kernel](https://github.com/eliottcassidy2000/abstract-structures/commit/43b4eeed4e047f7aa82037590a64e46c2bdd2e66): two aggregate reads leave a hidden signed direction; the additional sign is tested only when its derivative contributes against primes.
- [Marked large-square escape law](https://github.com/eliottcassidy2000/abstract-structures/commit/a1ada7569ca2a415219e8a950b13100a5aef1e73): at square-root width a prime-square multiplier has exactly one possible site; here the kth-root interval controls the actual prime-power correction deterministically.
- [Next-square translation](https://github.com/eliottcassidy2000/abstract-structures/commit/e382ae7334dea20537f6146dd970584fcff476b6): the square-root difference is an exact coordinate rather than an approximate 2√p bound; x=p+√p is the geometric midpoint of the two endpoints. The four uniform factors are a concrete parent-plus-three-child smoothing geometry. No genuine arithmetic phase inequality or unconditional Andrica proof is claimed.
