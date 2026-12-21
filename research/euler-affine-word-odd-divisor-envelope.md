# Exact odd-divisor envelope at even affine word budgets

In [Hadamard's integer envelope](https://github.com/eliottcassidy2000/math/blob/0ca727dd00c8e56232ab866579401fe33798f311/research/hadamard-affine-word-radius-exact-integer-envelope.md), a normalized integer polynomial P has P(2)=0, nonzero endpoints, and cost 2d+k with d=deg P and k=||P||_1. The original bound at B=2D+6 is 3^(D−1)+1. For D≥6 the exact maximum **odd divisor** of a nonzero |P(3)| in that budget is
    (3^(D−1)+(-1)^(D−1))/2.
This is a sharp envelope for odd divisors, not an assertion that the odd divisor attaining it is prime. It nevertheless nearly halves the safe threshold for odd prime moduli.

Use the bounds and contiguous Q-block decomposition in the linked proof, where P=(X−2)Q; thus P(3)=Q(3). Since P(3)≡k mod 2, separate even from odd k.

- Even k≥8: the linear-functional estimate |P(3)|≤k·3^d/9 together with the budget gives at most 8·3^(D−3), with subsequent even k decreasing the bound. An odd divisor is at most half of this.
- Odd k≥9: the same estimate gives |P(3)|≤3^(D−2), again decreasing thereafter. For k=7 a single Q-block has d≤5, giving at most 189; with two blocks the costs must be 3+4, so the larger placement is a high aligned pair and a low singleton, giving at most 4·3^(D−3)+1 (or the opposite placement gives 4+3^(D−2), which is smaller for D≥6). These bounds are all strictly below (3^(D−1)−1)/2 for D≥6.
- For k≤6 a single block gives at most 54. Two blocks cost exactly 3+3, so P(3) up to sign is 3^j±1 with j≤D−1. For j<D−1 the odd part is at most (3^(D−2)+1)/2. At j=D−1, exactly one sign gives a value congruent to 2 modulo 4, namely the displayed sign; its half is odd. The opposite sign has odd part at most (3^(D−1)+1)/4. Two monomials at distance D−1 give an admissible Q, so the bound is attained.

For D≥7, an immediate exact-prime consequence: any odd prime in the interval (4·3^(D−3)+1, (3^(D−1)+(-1)^(D−1))/2] is visible if and only if it equals the upper endpoint and that endpoint is prime. To check the reverse implication, all other cases above are bounded by the lower endpoint,. A proper prime divisor of the odd upper endpoint is at most a third of it and is also below the lower endpoint.
