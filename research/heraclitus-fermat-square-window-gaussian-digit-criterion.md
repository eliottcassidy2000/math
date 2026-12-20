# Exactly which Fermat square-test windows have Gaussian fluctuations

[Shannon's balanced-digit CLT](https://github.com/eliottcassidy2000/math/blob/cb7163e9a5ba80bc54a46ba18b237fedc9a3b128/research/shannon-fermat-square-window-gaussian-balanced-digits.md) makes each predictable variance deterministic. For arbitrary window lengths it need not be deterministic, but **the Gaussian limit holds exactly when the digit variance diverges**. This is a purely local Haar square-test statement, not a new factor or an all-index result.

Fix the test prime p from the [digit variance law](https://github.com/eliottcassidy2000/math/blob/1e985a80bc144fab0babaa912de816cd0342fd6e/research/heraclitus-fermat-square-test-window-variance-digit-law.md). Given N≥1, let I(N) count its base-p digits in {1,…,p−2}, and S(N) count adjacent transitions directly between 0 and p−1 (either order; do not bridge an interior digit). There exist constants depending only on p such that the variance σ_N² of the pass count is comparable to
```
1 + I(N) + S(N).
```
For *any sequence of window lengths*, the centered pass count divided by σ_N tends to the standard normal iff I(N)+S(N) tends to infinity. The law is exactly independent of where the window starts and of the matching phase. Balanced-digit windows satisfy the criterion, but so do alternating extreme digits with no interior digits. In contrast, arbitrary numbers of trailing zeros do not themselves help.

## The true carry, and its covariance

The one-digit congruence from the variance law gives an isometry t→B_t of the nonnegative indices, extending uniquely to a Haar-preserving bijection of Z_p, with
```
v_p(B_x−B_t)=v_p(x−t),   χ(ac(B_x−B_t))=χ(ac(x−t)).
```
Here ac is the first nonzero residue; the derivative unit is square. Thus replacing Y by B_X gives the ordinary p-adic square test X−t and a Haar X. Translating X removes any window start without changing even the joint indicator law. Use indices 0,…,N−1 below.

Let K be the number of base-p digits of N, let F_k expose X mod p^k, and put
```
r_k=N mod p^k,     J_k=1[X mod p^k < r_k],
d_k=floor(N/p^k) mod p.
```
The only unresolved class contains floor(N/p^k)+J_k of the original indices. Denote its conditional martingale variance at the next digit by A_k=V_k((d_k+J_k) mod p), using the pinned variance law. Informative digit increments are uniformly bounded in N (only the next p excess counts enter), and after K digits the remaining contribution differs from its expectation by at most one.

For k<l, expose l−k further digits. Comparing against r_l=p^k floor(r_l/p^k)+r_k gives
```
E[J_l | F_k] = (floor(r_l/p^k)+J_k)/p^(l−k),
Cov(J_k,J_l) = p^(−(l−k)) Var(J_k).
```
Write A_k=a_k+b_k J_k. Since the two possibilities a_k and a_k+b_k are nonnegative and uniformly bounded by C_p, |b_k| Var(J_k)≤E[A_k]. It follows that
```
|Cov(A_k,A_l)| ≤ C_p p^(−(l−k)) E[A_k],
Var(Σ A_k) ≤ C'_p Σ E[A_k].
```
The diagonal uses Var(A_k)≤C_p E[A_k]. If σ_N² diverges, Chebyshev gives predictable quadratic variation divided by σ_N² converging to 1 in probability; the uniformly bounded increments give the conditional Lindeberg condition. [Brown's martingale CLT](https://doi.org/10.1214/aoms/1177693494) applies, and the final one-test remainder has no effect. If σ_N² fails to diverge, there is a bounded-variance subsequence. Chebyshev for its standardized variables puts at least 3/4 of the mass in [−2,2], where a lattice of uniformly bounded variance allows only a uniformly bounded number of atoms. So along a further subsequence an atom of fixed positive mass survives in that compact interval, ruling out a normal limit.

## Count active digits, not their total depth

For either parity, V_k(0)=0 and the minimum of V_k(r) over 1≤r≤p−1 is positive. At even k, vanishing fluctuation would give (p+1)χ_E(b)=p·1_E(b)−r for every residue b, impossible because the nonzero right side has absolute value below p+1. At odd k positivity follows from the Bernoulli formula. Hence E[A_k] is comparable to the probability that the selected excess count is nonzero: 1 at each interior digit, f_k=r_k/p^k at digit 0, or 1−f_k at digit p−1. At an adjacent extreme switch the contribution of the new digit is at least (p−1)/p. Within each repeated extreme-digit run the contributions decay geometrically by 1/p. There are at most 1+I+S such runs. Finally the remaining conditional Bernoulli variance contributes a uniformly positive bounded term since N/p^K≥1/p. This proves the asserted equivalence.

Replay: 202 exact carry-covariance checks, p=17,257 and N=1,…,101, directly enumerated X mod p^K for fixed cuts K=3 and 2 respectively. Integer covariance of any chosen layer coefficients follows by summing p^(−(l−k)) Var(J_k); the replay used coefficients (N mod p^(k+1))(k+2)−k. These finite checks are for the clock calculation, not evidence substituted for the limit theorem.
