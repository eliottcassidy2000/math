# The first error beyond the clean-cohort expansion

The [all-order cohort expansion](https://github.com/eliottcassidy2000/math/blob/2164d377c4bb533d84d21ea2930f694467a55340/research/gilbreath-frozen-cohorts-all-order-asymptotic-moment-expansion.md) replaces each partial clean-prime coefficient by its limit. Its remaining error is smaller than any fixed power of survivor probability u. Nevertheless it has an exact leading scale and, for the 0-hit and 1-hit cohorts, a strict sign.

Fix the start of a clean tail, and take all primes up to X, with a_p=p-L. Let u be the single-site survival, K_j(X) the ratio of j-site joint survival to u^j, and K_j its positive limit. Write
```
T(X)=sum_(p>X) a_p^(-2).
```
The signed Taylor expansion at 1/a_p=0 gives
```
log[(1-j/a_p)/(1-1/a_p)^j] = -binom(j,2)/a_p² + O_j(a_p^(-3)).
K_j(X) = K_j[1+binom(j,2) T(X) + O_j(T(X)/X+T(X)^2)].
```
This is uniform in every fixed finite range of j. The cubic remainder sums to O_j(T(X)/X), and the second line has a plus sign because the omitted primes would *decrease* K_j. Also K_0(X)=K_1(X)=1 exactly. Partial summation and the prime number theorem give T(X)~1/(X log X).

For incoming factorial moments m_j, define the polynomial P(u)=sum_j (-1)^j m_j K_j u^j. The next term for actual full clearance C(X) is
```
C(X)-P(u) = T(X) (u²/2) P''(u)
              + O(T(X) u²/X + T(X)² u²).
```
In particular, if the input ever has at least two sites, C(X)-P(u)~m_2 K_2 u²/(X log X)>0. One must subtract the whole polynomial, not a finite truncation before its degree. For a ratio C_A/C_B, subtract the full rational expression P_A(u)/P_B(u). The corresponding first correction is
```
(T(X) u²/2) [P_A'' P_B - P_A P_B''] / P_B²
```
up to a remainder O(T(X)u²/X+T(X)²u²), since P_A,P_B approach 1. This is not generally the second derivative of the ratio: the omitted primes perturb numerator and denominator separately.

If moments of two incoming laws first differ at r≥2, subtracting the two exact errors before taking the ratio improves the order of the remainder: the difference has no j<r terms at all. Thus the first error for the ratio, after subtracting P_A/P_B, is
```
(-1)^r (m_r(A)-m_r(B)) K_r binom(r,2) u^r/(X log X) · (1+o(1)).
```
Indeed the denominator perturbation times P_A−P_B is only O(T(X)u^(r+2)). This shows how the first invisible higher moment sets the sign even in the smaller, beyond-all-orders correction.

For the frozen 0-hit and 1-hit cohorts, normalize away their sizes as in the linked replay. Their second factorial moments are approximately 46.25117798 and 37.82905849; hence
```
C_0(X)/C_1(X) - P_0(u)/P_1(u) ~ +8.41862 u²/(X log X).
```
The positive coefficient is not the negative coefficient of u² in the ordinary expansion of the ratio. To replay the new coefficient, use the linked code's J and k2, and output `k2*(J[0][1]-J[1][1])`; the tail bound in that replay controls the decimal error. The sign follows directly from the strictly ordered exact factorial moments and K_2>0.

Using [Mertens' product](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) and the convergent ratio between the shifted and ordinary products gives u~κ/log X with κ>0. Thus the correction really is beyond every power of u. In the cutoff coordinate its leading order is equivalently a constant times 1/(X(log X)^(r+1)) when the first differing moment is r≥2.

These are CRT completion probabilities, not asymptotics for actual consecutive primes.
