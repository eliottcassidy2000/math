# Exact local density of extendible marked returns

In the [integral block circuit](https://github.com/eliottcassidy2000/math/blob/09068a62164a31267d352396ad6372f59371ce60/research/absolute-shtuka-proper-chart-integral-return-smith-defect.md), keep the marked transport maps, not just the Smith group of the full join. For a prime p and Smith valuations 0≤s_1≤…≤s_r, choose the n marked block returns independently with normalized Haar measure on GL_r(Z_p). This elementary local model has an exact extension probability.

Let k count the positive s_j, let m_1,…,m_l be the multiplicities of the distinct valuations (including zero if present), and write
```
U = product_(i=0)^(k−1) (p^r−p^i)
    · p^[r sum_j (s_j−1)_+]
P = |GL_r(F_p)| / [p^sum_(i<j) m_i m_j · product_i |GL_(m_i)(F_p)|]
H = sum_(u,j) (s_j−s_u−1)_+ .
```
Then the exact probability is **1/(P p^H U^(n−1))**. The factor U compares the named returns on the finite domain of the overlap. The factor P p^H checks that the final return preserves the marked lattice it has to transport; the two need not fail at the same primes. An empty product is one.

**Derivation.** By Smith changes of basis it suffices to use A=diag(p^s_j). Right Smith frame changes simultaneously conjugate all named returns and preserve their Haar law; left Smith changes act only on the target lattice. The block equations of the cited construction require B_n−B_i to have its j-th column divisible by p^s_j for every i<n, and require (B_n)_(u,j) divisible by p^max(s_j−s_u,0). The second requirement modulo p gives block lower triangular invertible matrices in the flag of equal exponents. Their order is the denominator in P. After that check, every remaining constrained digit is independent uniform in its entry, imposing H further zero digits in total. Thus B_n passes with probability 1/(P p^H).

Given any such B_n, requiring the k named columns of B_i to agree modulo p has probability exactly 1/product_(i=0)^(k−1)(p^r−p^i): the selected columns are a uniform ordered independent k-frame. Given their first digits, each additional required digit is uniform independently under Haar measure, giving the rest of U. This probability is constant in B_n. The n−1 remaining returns are independent conditionally on B_n, proving the product.

All factors are exact also for uniform finite reductions modulo p^a for a≥max_j s_j, with a≥1. Thus the formula is an integer ratio of eligible reports at finite precision, not just a limiting heuristic. For example A=diag(2,6) and r=2 give extension probability 6^(-(n−1)) at 2, and (1/4)8^(-(n−1)) at 3: at 2 the lattice-stability factor is trivial, though the comparisons of different named returns are not. This refines the equal-return swap example in the original note. No factors here describe an arithmetic Frobenius or imply a global height estimate.
