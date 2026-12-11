# Critical-window crossover at the logarithmic Artin budget

The weight regimes above and below exponent one join in a single moving law, and the prime-number constant changes as one crosses the window. Let p be uniform among primes in [X,2X] congruent to 5 mod 8, and use the actual odd index of 2:

    B_α(p) = sum_(q odd prime | I(p)) (log q)/q^α,
    I(p)=(p−1)/ord_p(2).

Let S_α(z) be the same weight summed over every odd prime at most z. Uniformly when z→∞, z=o(log log X), and |α−1|log z is bounded,

    −log Pr(B_α(p)≥S_α(z)) ~ 2z.

This statement keeps the same target in close proximity to the varying ceiling and needs no decisions about which of the three fixed-α regimes to use.

## Explicit form at a moving target u

Let α=1+b/u with fixed b<1, u→∞. Put

    H(b)=−log(1−b)/b,   H(0)=1,
    C=5.361023272… .
    Z_b(u)=C^(1/(1−b)) exp(H(b)u).

If Z_b(u)=o(log log X), then

    −log Pr(B_(1+b/u)(p)≥u) ~ 2 Z_b(u).

For fixed b≥1 the event is eventually impossible, including at b=1. Thus the ceiling has an actual cutoff in this scaling: at b=1 the constant term, not the leading integral, decides feasibility.

## Proof of the budget-to-prime-address transfer

For the independent model, ρ_q=1/[q(q−1)]. At t=2z^α the log moment is

    K_α(t) = t S_α(z) − 2z + o(z).

For q≤z, ρ_q exp(t w_q)≥1, where w_q=log(q)/q^α, and each logarithm differs from t w_q+log ρ_q by O(1). The prime number theorem gives sum log ρ_q=−2z+o(z). For z<q≤Az, with fixed sufficiently large A, each summand is O(1), giving o(z). Above Az use exp(t w_q)≤q^(1/4), uniformly in the indicated window, and exp(v)−1≤v exp(v); the sum over even all integers is O(z^(1/4) log z)=o(z).

For transfer to actual primes expand the positive moment over squarefree d with local coefficients a_q=exp(t w_q)−1, restricting q≤2X since only these can occur. As in [the logarithmic proof](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807), for d≤D=(log X)^(1/100) uniform small Kummer Chebotarev gives the model majorant.

For D<d≤X^(1/3) use Brun–Titchmarsh with upper cost O(1/φ(d)); for d>X^(1/3) use O(log X/d) by counting integers p−1 divisible by d (d≤2X necessarily). Rankin with fixed ν=1/8 makes these ranges at most

    O(D^(−ν) P) and O(log X · X^(−ν/3) P),

respectively, where P=product_(q≤2X)(1+a_q q^ν/(q−1)). Crucially log P≤t S_α(z)+O(z). Indeed for q≤Az use q^ν/(q−1)≤1, contributing at most t S_α(Az); the difference t[S_α(Az)−S_α(z)] is O(z) by the PNT. Above Az the bound exp(t w_q)≤q^(1/4) gives O(z^(3/8) log z) after summing over integers. Thus the relative errors against exp(K_α(t)) vanish, because z=o(log log X). Chernoff now gives the desired lower bound on negative log probability.

Conversely force q|I(p) for every odd q≤z. The odd primorial lies in the small Chebotarev range; requiring all these marks has logarithmic cost (2+o(1))z. This proves the formula even at the exact threshold S_α(z).

## The constant term throughout the window

Write c=−log C=lim[S_1(z)−log z]. Partial summation using the prime number theorem with its classical zero-free-region error gives

    S_α(z) = integral_1^z x^(−α) dx + c + o(1)

uniformly in the critical window. One way to see uniformity is write S_α as the integral of x^(−α) against dθ_odd(x). After integration by parts against θ_odd(x)−x, the classical error times x^(1−α) is dominated by an integrable function of log x uniformly for x≤z, since x^(1−α) is bounded. The terminal error is o(1), and dominated convergence gives the same constant c as at α=1.

For α=1+b/u and z=Z_b(u), the integral is u−c+o(1). For b≠0 this is obtained by solving z^(−b/u)=1−b+bc/u+O(u^(−2)); the b=0 limit gives log z=u−c. Also the variation of S_α from z to (1+η)z tends to (1−b)log(1+η), for fixed η>0, with the corresponding negative variation for (1−η)z. This sandwiches u between the two exact prime-address thresholds, proves the claim, then lets η↓0. When b≥1, dominated convergence to infinity for α>1 gives the ceiling S_α(∞)=u/b+c+o(1). Since c<0, even b=1 falls below u.
