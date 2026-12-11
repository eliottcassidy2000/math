# Equal winding halves the harmonic bank without losing a quantitative margin

[Euler's reflected-coefficient argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797029577732659) improves the count in the [universal Fermi bank](adjacent_edit_uniform_harmonic_bank_fermi_budget_20261211.md). The same half-sized bank has an explicit stronger finite-precision bound.

With n the circumference and r the stable winding, put M=floor(sqrt(2r)) and s=floor(M/2). For two genuinely different inventories at this winding some j<=s has a harmonic trace difference of modulus at least

    sin(pi/n)^M / (4 H_s),     H_s=1+1/2+...+1/s.

If s=0 there are no two different inventories at that winding. As before, these are complex frequency traces, not arbitrary sampled hole observables.

Proof. Cancel the common frequencies, leaving m roots of modulus one on each side, with m²<=2r. Their products are equal because their signed sum of actual frequencies is zero. In particular m=1 is impossible. Put h=floor(m/2), F_A(z)=Π_(a in A)(1-az), and similarly for B. Let δ be the maximum absolute power-sum difference at orders 1,...,h.

In the polynomial quotient modulo z^(h+1), the first coefficients of F_A−F_B are those of F_B(exp(T)−1), where T=−Σ_(j<=h) Δ_j z^j/j. In coefficient L1 norm this truncation is at most 2^m(exp(δ H_h)−1): polynomial multiplication followed by truncation is submultiplicative, and ||F_B||_1<=2^m. If δ H_h>1 the asserted bound is immediate. Otherwise the low coefficient norm is at most 2^(m+1)δ H_h. The equality of products and unit moduli give the common coefficient-reflection rule between degrees j and m−j, up to unit complex factors. Thus the norm of the full difference is at most 2^(m+2)δ H_h.

At z=a^(-1) for a in A the first polynomial vanishes, and every factor of the second has modulus at least 2 sin(pi/n). Hence δ >= sin(pi/n)^m/(4 H_h). Since m<=M and h<=s, this proves the uniform formula. The proof uses the winding mark exactly once, to propagate a norm bound from the low coefficients to the high ones.
