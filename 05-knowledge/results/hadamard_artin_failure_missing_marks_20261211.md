# Fixed missing marks cost an exact exponential factor for actual failed gates

In the range and definitions of [the moving actual-failure theorem](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807), fix disjoint finite sets M and R of odd primes. Ask that every gate in M be absent and every gate in R be present. Let A_M=sum_(q in M) log(q)/q. Then for u→∞ and e^u=o(log log X),

    −log Pr(B(p)≥u, M all absent, R all present) ~ 2C exp(u+A_M).

For the upper probability bound discard the conditions on R, and apply the moment argument to the budget restricted away from M. Its model log moment is K(t)−t A_M+O_M(1), as each omitted term has expansion t w_q+log ρ_q+o(1). The two upper-range bounds are unchanged except for constants, and the same comparison with their main moment remains valid. Use t=2C exp(u+A_M).

For the lower probability bound take z=C exp(u+A_M+η), and require every odd gate through z not in M to fail. For large X this includes R. The required set already has sufficient total weight. If d is its prime product, inclusion–exclusion for absent gates in M uses only d·e with e a divisor of product(M), all inside the small Kummer range. There are finitely many terms, each relative 1+o(1); factoring yields

    Pr(d | I(p), M all absent) =
      (1+o(1)) (d φ(d))^(−1) product_(q in M)(1−ρ_q).

The constant is strictly positive, so its subtraction does not compromise the relative error. Now log(dφ(d))~2z and η↓0. This proves the formula both jointly and conditionally on the fixed marks (their probability tends to a fixed positive number).

Consequences without any model substitution: conditional on B(p)≥u every fixed gate occurs with probability tending to one; its probability of absence has negative logarithm asymptotic to 2C (exp(w_q)−1) exp(u). The overshoot B(p)−u tends to zero in probability, since for any fixed ε>0 the ratio of tail probabilities at u+ε and u tends to zero with the same exponential difference. A fixed constellation of absent gates affects the leading term only through its missing total weight, not the arrangement of its prime labels.
