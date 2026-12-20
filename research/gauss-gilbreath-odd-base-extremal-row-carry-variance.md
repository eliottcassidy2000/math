# Odd-base carry variance is maximized by a constant middle digit

For a fixed **odd prime q**, let M have intrinsic base-q length k, and let J be uniform on 0,…,M. Write C=v_q binom(M,J), and let B count the digits of M different from the middle digit (q−1)/2. Then
```
(q+1)k/[4(q−1)] − Var(C) = Θ_q(B) + O_q(1)
```
in the two-sided sense. In particular the leading maximum is (q+1)k/[4(q−1)], attained by the row M=(q^k−1)/2. For base 3 that is k/2 with all digits 1. The middle digit is unavailable in base 2, and there [Hardy's binary theorem](https://github.com/eliottcassidy2000/math/blob/c4bf9d261b482aa96168485b6c594965a1169fe5/research/hardy-gilbreath-carry-extremal-row-variance-stability.md) instead gives 2k/3 with alternating digits. The odd-base extremal condition is stable: within o(k) of maximal variance there must be o(k) nonmiddle digits.

## Proof

Use independent uniform base-q digits for the candidate J before imposing J≤M. If c_i is the borrow after i digits and m_i the i-th row digit counting from zero, then
```
Pr(c_(i+1)=1 | c_i=u) = (q−1−m_i+u)/q.
```
Thus with p_i=E c_i the free covariance is q^(i−j)p_i(1−p_i) for i<j. Summing gives Var(Σ c_i)=(q+1)/(q−1) Σ p_i(1−p_i)+O_q(1), because the geometric end correction is summable.

Condition now on c_k=0 so J is uniform on the genuine row and Kummer's count applies. Let w_i(u)=Pr(c_k=0 | c_i=u). For i<k both values are at least 1/q: the leading digit of M is ≥1, and from any borrow the last digit has conditional probability at least 1/q of resetting it. Their difference has magnitude q^(i−k), by the affine transition. Conditioning changes p_i(1−p_i) by O_q(q^(i−k)). For i<j<k the difference of the two conditional probabilities for c_j multiplies its free value q^(i−j) by
```
w_j(0)w_j(1) / [w_i(0)w_i(1)] = 1+O_q(q^(j−k)).
```
This follows by subtracting the two Bayes fractions, and the estimate uses w_i values as convex combinations of w_j values. These errors, together with the free covariances to the omitted last borrow, sum to O_q(1). The same variance expression therefore holds on the conditioned row.

Write x_i=p_i−1/2. The recurrence becomes q x_(i+1)=x_i+(q−1)/2−m_i. At a middle digit it contracts by q^−1. At every nonmiddle digit the next |x| is at least 1/(2q), since |x_i|≤1/2 and the new forcing is a nonzero integer. Hence Σ x_i²≥B/(4q²). Conversely each nonmiddle digit can restart at |x|≤1/2 and a subsequent middle run has bounded total squared cost, so Σ x_i²=O_q(B+1). Substitution of p_i(1−p_i)=1/4−x_i² proves the formula, including the uniform stability.

The [odd-base Pascal ledger](https://github.com/eliottcassidy2000/math/blob/da03129b1104db8818598419bb8bb8b976b49a98/research/nemenyi-gilbreath-odd-base-pascal-ledger-carry-parity.md) counts whole-cone source slots; the [quenched binary row analysis](https://github.com/eliottcassidy2000/math/blob/5a85a7aaee3471f362410260c5403a6082a8ccfb/research/erdos-gilbreath-carry-clock-quenched-row-variance.md) samples within a typical row; and the [local Fermat Brownian clock](https://github.com/eliottcassidy2000/math/blob/e12d1fa299f8872b3a994a34e0bc37e8de851bc3/research/gauss-fermat-local-square-test-brownian-variance-clock.md) instead uses predictive variance of a square test. They share a contracting carry but describe distinct observables. No prime-gap claim follows.
