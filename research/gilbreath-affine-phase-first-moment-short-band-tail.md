# The first absolute moment is exactly one short-band tail test

Assume RH. Retain Z=log R(L)+4, ell=log X, L uniform on X≤L≤2X with L≡3 mod 8. The [rare-jump result](https://github.com/eliottcassidy2000/math/blob/8d55099c9239db057eed82e16610588f754b25ad/research/gilbreath-affine-phase-rare-jump-law-under-rh.md) and [all higher moments](https://github.com/eliottcassidy2000/math/blob/bd6592fee40acfe45ad1a2681be5f241fbd10ce9/research/gilbreath-affine-phase-jump-moments-all-q-under-rh.md) leave q=1 at a different scale. Put b=log ell/ell and keep only the medium band
```
B_X = (1/(4b)) sum_(ell<s≤ell², s even) log((s+1)/(s−3)) 1_(L+s prime).
```
Then
```
E|Z| / b = 8 + 8 E[(B_X−2)_+] + o(1).
```
In particular the earlier [8,16] bracket narrows to **[8,12]** using a Bombieri–Davenport type upper bound, proved below directly on our mod-8 phase. This does not yet show that the upper tail at 2 vanishes. Unlike convergence of the full phase law, that one truncated expectation is exactly what the first absolute moment needs.

## 1. Remove sparse large jumps only after clipping

The prior RH decomposition at K=floor(ell²) gives Z = 8b−A−B+E, with ||E||_1=O(1/ell). Here A is the near read through ell, including log 3 and log 5; B=4b B_X is the medium read; both are nonnegative. The fixed-class PNT gives E(A+B)=8b+o(b) and E B=4b+o(b). The coarse near mean cannot be discarded from the untruncated expectation. But A/b tends to zero in probability: through M=ell/(log ell)^3 the chance of any prime is O((log ell)^−3). The expected signal from M<s≤ell is O(log log ell/ell)=o(b). This proves the probability assertion by Markov. Consequently the bounded difference
```
0 ≤ min(8b,A+B)−min(8b,B) ≤ min(8b,A)
```
has mean o(b). Now use |8b−y|=8b+y−2 min(8b,y) and x−min(2,x)=(x−2)_+. This gives the exact reduction in the introduction. It also gives the lower constant 8 without integrating the moderate-jump law.

## 2. The medium band has second moment at most four times its squared mean

For distinct even s,t≤ell² let d=|s−t| and write
```
Gamma(d)=prod_(p>2) (1−1/(p−1)^2)
         · prod_(p>2 dividing d) (p−1)/(p−2).
```
The [Bombieri large-sieve theorem](https://doi.org/10.1112/S0025579300005313) plus a one-dimensional Selberg upper sieve give, uniformly in these offsets on the fixed phase,
```
Pr(L+s and L+t prime) ≤ (16+o(1)) Gamma(d)/ell².
```
For clarity, sieve n+t conditional on n+s already prime and n≡3 mod 8, for n in [X,2X]. At a squarefree modulus m coprime to 2d, the first prime must be in one reduced class mod 8m, with main term (li(2X+s)−li(X+s))/(4 phi(m)). A prime dividing 2d may be omitted: 2 is already excluded, and the two forms agree at any odd prime dividing d. For Selberg weights supported on r≤R=X^(1/4)/ell^C with C sufficiently large, the relevant moduli 8 lcm(r1,r2) are within the Bombieri–Vinogradov range. The total error is o(X/ell²) even after the divisor weights. For example, the optimal weights satisfy |lambda_r|≤prod_(p|r)(1−1/(p−1))^−1=O(log R), and the number of squarefree pairs with lcm m is 3^omega(m). Cauchy–Schwarz combines the unweighted maximal Bombieri–Vinogradov estimate with the elementary bound E_m≪X tau(m)/m for each residue-count error. The resulting weighted second sum is O(X ell^C') by the Euler product over the squarefree m, so increasing the log saving in Bombieri–Vinogradov makes the final error negligible. The endpoint maximum covers every s in our range.

The Selberg denominator here is
```
G_d(R)=sum_(r≤R, (r,2d)=1) mu(r)^2 prod_(p|r) 1/(p−2)
       ∼ (log R)/(2 Gamma(d)).
```
Uniformity can be seen without a new sieve input: factor its Dirichlet series as zeta(1+z) times an Euler product. The product at z=0 is 1/(2 Gamma(d)); its absolute coefficient sum with two logarithmic moments is O((log(2ell))^C'') since nonabsolutely convergent-looking first terms occur only at the exceptional primes dividing 2d. More explicitly the local deviation is O(1/p²) off those primes and O(1/p) at them; summing log-weights by the Euler product gives this bound. Convolve against sum_(m≤y)1/m=log y+O(1) to obtain a uniform error polylogarithmic in ell, negligible relative to log R/Gamma(d). The upper sieve main term divided by the sample size X/8 is thus (2/ell)(2 Gamma(d)/log R), giving 16 Gamma(d)/ell². This is the weighted-sieve factor four over the two-marginal heuristic, not an assumed prime-pair asymptotic.

The weighted average of Gamma over the even-offset pairs in the medium band is 1+o(1). To check this directly, put s=2i, t=2j and expand
```
Gamma(2(i−j)) = C2 sum_(a|i−j, a odd squarefree) prod_(p|a) 1/(p−2),
C2=prod_(p>2)(1−1/(p−1)^2).
```
The weight log((2i+1)/(2i−3)) is asymptotic to 2/i and decreasing throughout the band. For a fixed a, its mass on each residue class is W/a+o(W), where W is the total weight; this follows by integral comparison. Omitting the diagonal changes the weighted mass by o(W²). For arbitrary a, fix i and compare the sum over j>i with j≡i mod a to its decreasing integral at spacing a, giving a bound O(W²/a) on the ordered-pair weight after both directions are included. The coefficients times 1/a are summable, and their Euler product is exactly 1/C2. Dominated convergence proves the averaged value. The diagonal prime terms are o((E B)²) since their sum is O(ell^−2), while E B has the extra log ell factor. Therefore E B_X²≤4+o(1).

For x≥0, min(2,x)≥x−x²/8. Using E B_X=1+o(1) gives E min(2,B_X)≥1/2+o(1), or E[(B_X−2)_+]≤1/2+o(1). The retained first-moment identity proves the refined upper constant 12.

## 3. A sufficient sharper input, stated separately

If one could bound the Selberg integral by O(Xh log X) uniformly for h≥log X·(log log X)^3 up to X, the same long-part partial summation could start at K=ell(log ell)^3, instead of ell². Its normalized stochastic L² error would be O(1/sqrt(K ell)). Prime powers cause only O(log ell/K+ell log ell/sqrt X) uniformly: in the normalized prime count the weight of an ath power is 1/a, and each a≥2 has spacing at least sqrt X. The shorter deterministic shift would then be 4 log K/ell=(4+o(1))b. Nonnegativity of the near part gives the matching upper constant 8. This sharper Selberg input is **not** used in the [8,12] bracket; the exact tail reduction in section 1 identifies a potentially weaker way to close the gap.

Archive transfers: [the 7-clock stop-loss law](https://github.com/eliottcassidy2000/math/blob/89f2dd5099dce68c605257e4a5bc164f7789762b/05-knowledge/results/heraclitus_clock_chiral_weak_tv_all_depths_20261211.md) suggests keeping one threshold functional; [Ramanujan truncation's second moment](https://github.com/eliottcassidy2000/math/blob/89f2dd5099dce68c605257e4a5bc164f7789762b/01-canon/theorems/THM-877-ramanujan-truncation-second-moment.md) suggests extracting the actual divisor-weighted pair sum; [the Pollock logarithmic crossover](https://github.com/eliottcassidy2000/math/blob/89f2dd5099dce68c605257e4a5bc164f7789762b/05-knowledge/results/shannon_pollock_exceptional_log_crossover_20261211.md) suggests not imposing the short-scale or long-scale formula on the intermediate band.
