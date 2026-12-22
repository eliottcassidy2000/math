# The bounded-slack carry regime has quadratic length

[Riemann's mesoscopic crossover](https://github.com/eliottcassidy2000/math/blob/ffffd5651c59cc92a2f4d86550ea2ec9b423ef91/research/riemann-principia-carry-mesoscopic-cap-crossover.md) proves the asymptotic coefficient when the effective depth log_(81/64)(b/E) tends to infinity. At bounded depth the continuous approximation has grid errors of constant order. Nevertheless the order of the length remains determined.

**Theorem.** Fix positive constants rho<=R. For integers r tending to infinity let b=17^r and digit cap D=17b+E with rho*b<=E<=R*b. In the unrestricted signed integer carry model,
```
c_R r^2 <= L_min(r) <= C_rho r^2
```
for all sufficiently large r, with positive constants independent of E and r. Thus the bounded-depth crossover is genuinely quadratic. This includes E/b tending to any positive finite constant. We do not identify the limiting quadratic coefficient.

Write a=64/81 and e_j=81y_j-64y_(j+1), y_0=b,y_L=0. The vanishing Hasse marks imply sum_{0<=j<L} e_j P(j)=0 for every real polynomial of degree less than r, and telescoping gives sum a^j e_j=81b. All |e_j|<=D.

## Lower bound: cardinal Fejer polynomials on the integer grid
Let B=17+R, so D/b<=B. Choose a fixed positive integer K such that B*a^K/(1-a)<81/4. Choose a fixed delta>0 with B*delta/(1-a)<81/4. We show that if L<=c_R*r^2 then
```
|e_k|/D <= delta   (0<=k<K)
```
for a sufficiently small c_R. This is stronger than a fixed-width signed-prefix lower test at bounded depth, where the forced-prefix deficit is not negligible.

Pad by zero digits after the terminal carry to N+1 sites, N=floor(c_R*r^2), increasing c_R harmlessly by a vanishing rounding error if needed. Define the normalized polynomial Fejer kernel
```
F_m(t) = [sin(m theta/2)/(m sin(theta/2))]^2,
theta=2 arcsin sqrt(t).
```
It is polynomial in t of degree m-1 by the cosine expansion of the squared geometric sum. F_m(0)=1, and on 0<t<=1 it has 0<=F_m(t)<=min(1,1/(m^2*t)). The real polynomial extends to all real t; no bound is needed at negative arguments.

For each fixed k<K put s=k+2 and take m=1+floor((r-1-k)/s). On the whole grid define
```
P_k(j)=binom(j,k) F_m((j-k)/(N-k))^s.
```
Here binom(j,k) denotes the polynomial, and P_k has degree k+s(m-1)<=r-1. It vanishes at integer j<k, equals one at k, and is nonnegative subsequently. For j=k+h, h>=1,
```
P_k(k+h) <= C_k h^k [(N-k)/(m^2*h)]^(k+2)
           <= C'_k c_R^(k+2) h^(-2)
```
for large r, since m is comparable to r/(k+2) and binom(k+h,k)<=C_k h^k. The constants depend only on k. Choose c_R sufficiently small that the sum over h>=1 is <=delta for all k<K. Orthogonality to P_k gives the promised estimate for e_k. This is a discrete cardinal test: it pays for actual integer endpoints, not their continuum measure.

As a result,
```
81 = |sum_j a^j e_j|/b
 <= B*delta/(1-a)+B*a^K/(1-a) <81/2,
```
a contradiction. This establishes the quadratic lower bound for every fixed upper ratio D/b. It applies even if r marks are more than the unpadded word length; padding preserves every mark.

## Upper bound: fixed ramp and the real-tail box at a large quadratic grid
For E>=rho*b and all large r, the standard greedy integer ramp
```
y_(j+1)=max(0,ceil((81y_j-D)/64))
```
first reaches zero at an index s bounded in terms of rho only. Indeed, before clamping, d_j=b-y_j grows by d_(j+1)>=(81/64)d_j+E/64-1, and a bounded number of iterations makes d_j>=b. The ramp obeys the digit cap, including its last edge. All ramp amplitudes lie between zero and b.

Take I={s+1,...,s+1+M}, M=ceil(C r^2), C a large fixed constant. For any polynomial p of degree <r, let S=sup on the continuous interval J spanning I and I1=int_J |p|. The standard Legendre reproducing bound gives S<=r^2 I1/M. The L1 Markov variation estimate proved in section 2 of [Kaczynski's sign-profile construction](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md), after rescaling, gives Var_J(p)<=K0 r^2 I1/M. The lattice sum differs from I1 by at most this variation plus endpoint terms O(S), hence sum_I|p|>=(1-K1/C)I1. In particular this is comparable to I1 at a sufficiently large fixed C. We do not need a grid error tending to zero.

The exact required functional on the real tail from [Kaczynski's exterior measure](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md) is
```
F(p)=-(64b/81) sum_(h>=1) a^(h-1)p(-h) - sum_(j<s) y_j p(j).
```
At all these exterior positions Chebyshev extrapolation yields
```
|p(-h)|<=S exp(2r sqrt((s+1+h)/M))
         <=S exp(2 sqrt(s+1+h))
```
for C>=1, and the finite ramp receives the same bound with h=0. The geometric weights make the total <=K_rho*b*S. Therefore |F(p)|<=K_rho*b*r^2 I1/M. Choose C so large, depending only on rho, that this is <=(b/10)sum_I |p| for all tests.

By convex separation the real box |y_j|<=b/10 on I realizes the entire required r-moment vector simultaneously. Keep the ramp and terminal zeros prescribed. The tail and joins obey |81y_j-64y_(j+1)|<=145b/10<17b. Its first r Taylor coefficients are integral because the exterior target at b=17^r and the ramp are integral. [The integer quotient rounding lemma](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md) preserves those coefficients and physical support, changing each carry by <=2^(r-1). This changes any edge by at most 145*2^(r-1)=o(b), still within D. The length is M+O_rho(1), proving the upper bound.

This upper construction does not use smoothing: at bounded depth a sufficiently large quadratic interval already leaves enough slack to fit the 145 factor. For each fixed cap ratio, the unknown exact coefficient should incorporate the actual discrete endpoint tests, unlike the continuous long-ramp first-root coefficient. No statement about the pinned phase is made.

## Three fresh archived mechanisms
- [July binary-shifted comb Fejer localization, THM-2121](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-2121-effective-fejer-localization-for-binary-shifted-combs.md) gives explicit finite detection from a kernel tail bound; here its endpoint square becomes a polynomial, and powers enforce summable spill on the integer sites.
- [Session 199 physical tournament interpolation](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/session199/physical-interpolation/PROOF.md) distinguishes gaps in a fixed retained-root block from what other constructions can realize. We likewise pad the physical word with exact zeros and interrogate its fixed sites, instead of extrapolating the continuum sign law past its regime.
- [Chan–Pak decoded geometric recoloring kernel](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/chan_pak_geometric_recoloring_kernel_full_hilbert_series_20261210.md) removes named collision factors before interpolation; here binom(j,k) removes exactly the earlier sites rather than relying on a small generic leakage. This analogy does not transfer the Hilbert-series identity itself.

Read-only [Principia frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) still separates these unrestricted existence bounds from same-orbit pinned selection. Gilbreath's original wall remains open.

## Uniform lower bound when the relative allowance also diverges

The cardinal test gives a further tradeoff, not requiring a compact cap ratio. Put B=D/b>=17 and K=max(1,ceil(log(4B/(81(1-a)))/log(1/a))+1). Then K is comparable to 1+log B and the discounted tail after K digits is <81b/4. For an absolute c>0,
```
L_min >= c max(r, r^2/(1+log B)^2).
```
To see this uniformly when K<=r/4, use the same P_k for 0<=k<K but take the common power s=2K+2 and m=1+floor((r-1-k)/s). For large r with K<=r/4, m>=c_0 r/K. On a padded grid N<=c_1 r^2/K^2, T=(N-k)/m^2<=C_0*c_1. The elementary binomial bound binom(k+h,k)<= (h+1)^k<=2^K h^k gives the total tail of P_k at most
```
2*2^K T^(2K+2),
```
using s-k>=2. Choose the fixed c_1 so T<=1/16. This leakage is at most 2*(1/128)^K, much smaller than 81(1-a)/(4B), by the definition of K (and the bound B<= (81(1-a)/4) a^(-K) for these choices). A word of length <=c_1 r^2/K^2 therefore contradicts the discounted identity exactly as before. If the proposed padded grid has N<K or K>r/4 the degree lower bound L>=r+1 already dominates the claimed bound, up to an absolute constant. This is not claimed sharp for growing B.

Lagrange and Gauss independently obtained the compact-ratio quadratic order, both using endpoint localization; the growing-ratio estimate is an additional consequence of paying the degree of every cardinal test uniformly.
