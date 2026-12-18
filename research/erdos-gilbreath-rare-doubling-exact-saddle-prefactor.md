# Rare-doubling survival: sharp prefactor and two dyadic phases

In the synthetic prefix automaton, a step doubles the height with probability p and otherwise subtracts one; zero is absorbing. Let S_p(n) be survival forever from a fixed positive integer n. This extends the [two-term law](https://github.com/eliottcassidy2000/math/blob/704d45f4075d4099973054f8dd544f9a89693b79/research/weil-gilbreath-prefix-biased-survival-dyadic-geometric-budget.md) and [linear coefficient](https://github.com/eliottcassidy2000/math/blob/cde54c6a508b3714589df0fdd9ab40440a66694a/research/hardy-gilbreath-rare-doubling-linear-log-coefficient.md). It is a survival statement in this model, not an estimate for actual prime gaps.

Write L=log(1/p), c=log 2 and u=L/(cn). For the independent geometric waiting times W_i with P(W_i=k)=p(1−p)^k, put D=Σ_i 2^(−i) W_i and F_p(u)=E exp(−uD). The waiting-time representation gives S_p(n)=P(D≤n). The exact relative equivalent is

    S_p(n) ~ exp(un) F_p(u) / sqrt(2π L/c).

In particular,

    log S_p(n) = −L²/(2c) − L log L/c
                 + [(1+log(cn))/c − 1/2] L − (1/2)log L + O(1).

Even the bounded term can be specified to o(1) by two period-one functions, below.

## The threshold window under exponential tilt

Use the tilted probability dQ=exp(−uD)dP/F_p(u), and set Z=uD, x_i=u 2^(−i). Under Q the W_i remain independent geometric with continuation probability q_i=(1−p)e^(−x_i). For p≤x_i≤1 the mean and variance of x_i W_i are each 1+O(x_i+p/x_i). The sums of the two errors over this range are bounded geometric sums. For x_i<p the mean and standard deviation are O(x_i/p); for x_i>1 the mean is O(x_i e^(−x_i)) and variance O(x_i² e^(−x_i)). These outer sums are bounded. The sum of the third absolute central moments is O(L): each intermediate term is O(1), while the outer terms are bounded by constant multiples of (x_i/p)^3 or x_i³e^(−x_i). Consequently

    E_Q Z = L/c+O(1) = un+O(1),    V=Var_Q Z=L/c+O(1).

The [Berry–Esseen bound](https://doi.org/10.1090/S0002-9947-1941-0003498-3), applied first to partial sums and then by convergence, gives Q(Z∈I)=O(1/sqrt(V)) uniformly over intervals I of length one. For the exact constant use the geometric characteristic functions: each factor has squared modulus

    [1+2q_i(1−cos(t x_i))/(1−q_i)^2]^(−1).

On any fixed |t|≤T, use just the factors p≤x_i≤min(1,1/T). There are L/c+O_T(1) of them, and their moduli are at most (1+C t²)^(−1/2), since q_i is bounded below, 1−q_i≤2x_i, and |t x_i|≤1. This bounds the full modulus by exp(−c_T L t²) there. Under t=s/sqrt(V) the characteristic function centered at un tends to exp(−s²/2), by the third-moment estimate and E_Q Z−un=O(1).

For a Schwartz test with compactly supported Fourier transform, Fourier inversion and dominated convergence therefore give

    sqrt(V) E_Q f(Z−un) → (2π)^(−1/2) ∫ f.

The unit-interval bound extends this to all Schwartz tests by cutting off their Fourier transforms and using convergence in Schwartz seminorms. It gives vague convergence to an atomless limit. Thus it also applies to exp(y) 1_{y≤0}: first truncate on the left, then use vague convergence at the endpoints, and bound the discarded tail by summing e^(−k) times the uniform unit-interval bound. Its integral is one. Undoing the tilt proves the equivalent, with no assumption that the tilted law has a continuous density.

## The two phases

For x>0 write A(x)=log(min(1,x)/(1−e^(−x))) and B(x)=−log(1+min(x,1/x)). Let

    P_A(s) = Σ_(j∈Z) A(2^(s−j)),    P_B(s) = Σ_(j∈Z) B(2^(s−j)),
    J(s) = {s}(1−{s}),    a=log(u)/c,   b=log(u/p)/c.

Both sums are absolutely convergent, continuous and periodic. The bounded term in the displayed log expansion is

    (1/2)log(c/(2π)) + P_A(a) + P_B(b) + (c/2)[J(a)−J(b)] + o(1).

To see this, subtract from each log Laplace factor the clipped part −(log(x_i/p))_++(log x_i)_+. For x_i≥sqrt(p) the remainder is A(x_i)+O(p/min(x_i,1)); for x_i<sqrt(p) it is B(x_i/p)+O(x_i). In the first range the B terms omitted cost O(sqrt(p)); in the second the omitted A cost O(sqrt(p)). The errors sum to o(1), as do the added negative-index tails of A and B. Finally the exact ramp sum Σ_(i≥0)(z−ic)_+=z²/(2c)+z/2+(c/2)J(z/c) for z≥0 evaluates the clipped terms. The two phases track x≈1 and x≈p separately. The factor L^(−1/2) comes instead from the short window at the survival threshold under the tilted law.

The normalization by accumulated doubling is also used in the [same-address descent atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md): it retains additive debt where a bare multiplicative clock would lose it. Here the independence of the debts is a model assumption, not a transfer to Collatz or to Gilbreath's prime difference array.
