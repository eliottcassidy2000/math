# Root-branch colors split the Pollock edge into a four-coordinate Dirichlet mass law

2026-12-11. We retain the physical marked root of the common step, not only the Frobenius species of each of its prime divisors. This refines [the size and Gaussian law](kaczynski_pollock_edge_arcsine_factor_mass_gaussian_independence_20261211.md) on actual carry-bank targets.

For each good prime q|G in the full edge, the raw carry coordinate v read modulo q is one of the roots of f(v)=750v³−450v²+25v+24. Give a transposition prime the single color T, and give each split prime color S₁,S₂,S₃ according to the increasing order of the residue representative of that actual root in {0,…,q−1}. At repeated good powers the marked root has the unique lift. Define the four masses by summing v_q(G)log q/log G for every prime of the indicated color. Then the joint limiting mass vector is

    Dirichlet(1/2, 1/6, 1/6, 1/6).

It is independent of the Gaussian two-species counts, the normalized step/radius, and any specified allowed chart for G. Equivalently one can fix an allowed chart and obtain the very same four-coordinate distribution. The finitely many ramified or omitted color primes have vanishing normalized log mass. This is a finer statement than the Beta(1/2,1/2) split fraction: conditional on the total split mass, its three relative root masses have Dirichlet(1/6,1/6,1/6) distribution, independent of that total by the elementary Dirichlet density change of variables.

## Retain the actual roots in the lattice count

For a fixed G=d and an allowed CRT witness phase modulo L, each possible root modulo d gives one residue coset modulo Ld by the composite-step argument. In its coarea estimate the main term per coset is the same, with absolute o(1) error in units of the common cell factor, uniform in d and residue coset. Hence arbitrary subfamilies of root choices can be counted with the same replacement: the total error is bounded by that uniform error times the complete number of cosets. Their weighted sum is lower order by the earlier coarea theorem. This gives the exact asymptotic arithmetic model of a ρ(d)-weighted step followed by a uniform root of f modulo d. Conditional on d, CRT makes the individual prime-power roots independent uniforms. At split primes the ordered root index is therefore exactly uniform; at a transposition prime there is only one root. The approach does not require equidistribution of root representatives in real intervals. For each macroscopic prime, the color probabilities in the limiting size-biased order are consequently (1/2,1/6,1/6,1/6); they are independent of its size, residue class and other colors. The same bounded subfamily argument and the residual-factor Gaussian law show joint independence of all earlier observables. Exceptional finitely many bad primes have bounded power coefficients, so v_q(G) is tight at each and contributes o(1) log mass.

For completeness, independently color a uniform stick-breaking sequence with probabilities α_i, Σ α_i=1. Its color vector M satisfies M≍U e_B+(1−U)M' with independent uniform U, color B of law α and copy M'. The mixed moments are uniquely determined in increasing total degree by this identity (the unchanged-moment term has coefficient 1/(n+1)). The Dirichlet moments ∏_i (α_i)_(n_i)/n! satisfy the recursion: the term decrementing n_i by k≥1 has integrated binomial factor n_i!(n−k)!/[(n_i−k)!(n+1)!], and the remaining summation uses α_i Σ_(r<n_i)(α_i)_r/r!=(α_i)_(n_i)/(n_i−1)!. Hence the claimed Dirichlet vector follows; the compact simplex is moment determining.

## Fixed-prime endpoint of the same dictionary

For any fixed finite collection of good primes q∤5L, their v_q(G) and actual root labels have limiting independent laws, also independent of the macroscopic partition and centered Gaussian counts. If b=ρ(q)∈{0,1,3}, put Z_q=1+b/(q−1). Then

    P(v_q(G)=0)=1/Z_q,
    P(v_q(G)=k)=b q^(−k)/Z_q   (k≥1),

with uniform labels among the b roots when selected. Indeed prescribe the exponents first, factor out the fixed prime powers and remove their Euler factors from the residual mean. For good primes the reciprocal local factor (1−t)/(1+(b−1)t) is absolutely convergent at t=1/q (the possible q=2,3 are excluded). Hence fixed-prime removal by convolution gives the same unit-class mean times Z_q^(−1). Its finite Euler changes do not alter the Gaussian asymptotic. The tail in each exponent is O(q^(−k)), by the same upper bound on the unmarked residual sum, so fixed exponents suffice. Appending these finitely many conditions to the size-biased calculation leaves residual scales diverging and supplies the asserted joint independence. This theorem does not count Pollock representations away from the specified edge bank.
