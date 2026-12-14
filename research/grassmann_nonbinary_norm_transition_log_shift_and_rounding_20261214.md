# The nonbinary circuit transition has an explicit logarithmic shift

Sharpen the [entropy transition](https://github.com/eliottcassidy2000/math/blob/64c3425bf955fa99c76dbcb44112a3935f4661f0/research/grassmann_nonbinary_circuit_norm_entropy_transition_20261214.md) for every fixed q≥3. Keep the original-minus-dual convention and let j=a−1 at precision p^(fa), q=p^f. Put theta for the solution of H(theta)+theta log q=log(q−1), and define

    kappa = log(q(1−theta)/theta),
    K = ((1−theta)/(1−(1−1/q)theta))^2,
    J_m = theta m + ( (3/2) log m
                     + log(theta sqrt(2 pi theta(1−theta))/K) ) / kappa.

After the exceptional first nonzero comparison, the comparisons whose alternating sign would be positive stay positive. Among those whose alternating sign would be negative, the comparison is positive below J_m−o(1) and negative above J_m+o(1). Thus only an integer of the appropriate parity within a vanishing window of J_m can remain undecided by this asymptotic. There are

    (1−theta)m − (3/(2 kappa)) log m + O_q(1)

strict sign reversals, with ties omitted. The logarithmic shift comes from comparing a binomial prefactor m^(−1/2) with a circuit correction proportional to m, not from a coarser error bound.

## Coefficient ratio

In the previous notation, A=(1+qy)^m/(1+y)^2 and B=(1+qy)(1+y)^(m−2). For j=theta m+O(log m), the exact positive expansion gives

    [y^j]A / (binom(m,j) q^j)
    = E [ (m−j)(m−j−1) / ((m−Z)(m−Z−1)) ],
    Z ~ Binomial(j,1−1/q).

This is just the termwise ratio from the positive binomial expansion. It tends to K uniformly in that window: Z/m converges uniformly in probability to theta(1−1/q), and the denominators are bounded below by a positive constant times m² because Z≤j. The term B is exponentially negligible there, and the yA term is exponentially smaller than Q A, where Q=q^(m−1). Thus the magnitude of the main signed coefficient is Q K binom(m,j)q^j (1+o(1)). The correction has magnitude C((q−1)j−q) = Q (q−1)^m theta m (1+o(1)).

Uniform Stirling and a first-order Taylor expansion (the quadratic term is O_q((log m)^2/m)) give the main-to-correction ratio

    exp(kappa (j−J_m)) (1+o(1)).

All relative errors are uniform for j=theta m+O(log m). Outside that window the earlier theorem already controls both signs. Inside, a positive alternating sign reinforces the positive correction, and a negative alternating sign changes the comparison when this ratio exceeds one. This proves both the rounding statement and the refined reversal count. For m=400,q=3 the center is j≈78.635; exact coefficient arithmetic places the last failure of strict alternation at j=78 and the final alternating run starts at a=80 (321 field-sized reads including the last).
