# The late Haar Collatz phase flattens at a quantitative rate

This strengthens [Ramanujan's fixed-late to critical matching](https://github.com/eliottcassidy2000/math/commit/87ea4f0a4ebd211c028edab80b1c39aeab91e114) in the same supercritical inverse-word model. We bound the phase contrast, not the convergence rate of the forward Goldie amplitude, and make no claim about integer Collatz or joint uniformity in the actual stopping-time variable.

Fix the supercritical model parameter, let L=log 6, alpha=log 2/log 6, eps=theta-kappa>0, and let P_theta(phi) be the fixed-late periodic coefficient. With its exact phase mean Pbar_theta, we have
```
sup_phi |P_theta(phi)/Pbar_theta - 1|
  <<  1/J + eps sum_(1<=j<=J) 1/(eps+||j alpha||)
```
for every integer J>=1, with constants depending only on the fixed model. In particular there is an elementary effective bound O(1/log(1/eps)). If ||j alpha||>=c j^(-tau), the error is also O((eps log(1/eps))^(1/(tau+1))); an effective finite tau is supplied by [Matveev's logarithm-form theorem](https://m.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper). The optimized finite sum gives a usable model-specific bound even without choosing a universal irrationality exponent.

## A linear small-divisor bound from two consecutive lengths

Keep the notation F,b,b'=b 2^theta,z,R,M used in the matching note. For j nonzero put lambda=theta-2 pi i j/L. The exact denominator in the unguarded Mellin recursion is
```
1-E_b M^lambda = 1-F(b' exp(-2 pi i j alpha)).
```
The factor exp(2 pi i j) from M's constant term is one. Ramanujan's real pole asymptotic gives 1-F(b') asymptotic to a positive constant times eps, and b' tends to z. Let d=||j alpha||. For small d the imaginary part has magnitude at least c d, by Taylor expansion and z F'(z)>0. The triangle inequality also gives magnitude at least 1-F(b'). For d bounded away from zero, strict inequality |F(z exp(2 pi i j alpha))|<1 holds uniformly: the positive lengths 2 and 3 have consecutive exponents. Consequently the denominator is bounded below by c(eps+d), linear in the distance to the small divisor.

The numerator E_b[(1/3+MR')^lambda-(MR')^lambda] is O(1+|j|) uniformly near the critical tilt. Integrate the derivative in the positive real variable between MR' and 1/3+MR'. The magnitude contributes |lambda| times the lower moment bound from the matching note; there is a fixed positive lower bound for MR' since M>=2/3 and R'>=1/3. The first-letter guard changes this estimate by at most a uniformly summable geometric factor: rewrite each R^lambda as (MR')^lambda plus that same derivative remainder, multiply by (b')^-o 1_(ell>o), and sum in o. The coefficient of E_b R^lambda in the leading term is O(1), since E_b M^theta=F(b')<=1 and b' stays away from one.

Ramanujan's total guard mass J_theta is comparable to 1/eps. Thus the guarded circle probability nu_theta of the matching proof has |nu_hat_theta(j)| <= C eps (1+|j|)/(eps+d). The periodizing kernel has uniformly bounded variation and strictly positive mean 1/(theta L); that integral is exactly Pbar_theta/J_theta. The [Erdős–Turán discrepancy inequality](https://users.renyi.hu/~p_erdos/1948-03.pdf) for a circle probability, followed by integration of translates of the bounded-variation kernel, gives the displayed estimate, including uniformly at its jump points.

## Two rates from the same estimate

For nearest n to j alpha, the unequal integers 2^j and 6^n have max at most sqrt(6) 2^j. The logarithm difference is therefore at least c 2^-j. Taking J=floor(log_2(1/eps)/2) gives eps sum 2^j=O(sqrt(eps)) and the elementary rate.

If ||j alpha||>=c j^-tau, the points {j alpha}, 0<=j<=J, are separated by at least c J^-tau. Ranking their circle distances to zero bounds the kth inverse distance by C J^tau/k, so the sum is O(J^tau log(2J)). Balance this against 1/J to get the power rate. This uses separation between frequencies, not J repetitions of the worst denominator. The logarithm-form theorem applies to j log 2 - n log 6 because 2 and 6 are multiplicatively independent and |n|=O(j).

The elementary nearest-integer arithmetic was replayed for j=1,...,680 by exact comparisons of 2^(2j) against 6^(2n-1) and 6^(2n+1), with the n=0 lower endpoint handled separately. The analytic inequalities apply to all j. The physical integer Collatz conjecture and Euclid's separate finite-game block exclusion remain outside the theorem.
