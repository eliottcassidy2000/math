# Many-shore Euler coupling: shared-prime attraction and sharp asymptotic decorrelation

23 Dec 2026. Extends [Gauss's two-register survivor Euler coupling](https://github.com/eliottcassidy2000/math/commit/e1e38f778d624f18e63e87cb8823f05ac5930048) as a many-shore **model**. The original Collatz interpretation is established for two registers in the cited result; no claim that actual m-shore survival induces this law is made.

Fix r>1, and for m>=2 take m positive odd integers with joint probability proportional to
    product_i a_i^(-r) product_{q odd prime|product_i a_i} beta_q,
    beta_q=(q-1)^2/(q²-q+1).
This charges a prime once, no matter how many shores it appears on. Compare P_m to Q_m, the law of m independent odd zeta(r)-weighted integers. Valuation banks on distinct primes are independent in both.

## The local hidden register

For each q let t=q^-r, a=(1-t)^m, beta=beta_q, delta=(1-beta)/beta=q/(q-1)^2. Under Q, each exponent is independent geometric with probability (1-t)t^u. Under P, the all-zero bank has weight 1 and every other bank beta, relative to the raw t^sum weights. Thus P is an exact mixture: with probability w=beta/[beta+(1-beta)a]=1/(1+delta*a) use the Q bank, otherwise insert the all-zero bank. The support indicator vector has joint inclusion moment w t^j for ANY j distinct shores. Its joint cumulant equals t^j times the jth cumulant of a Bernoulli(w) variable (expand the moment-cumulant partition identity). In particular every pair has strictly positive covariance w(1-w)t², recovering Gauss at m=2. Positive exponent magnitudes conditioned on their support are independent shifted geometrics; all the dependence lives in one shared prime occupancy bit, not in carry height.

## Exact chi-square and optimal global distance as m grows

Although every pair is attractive for every finite m, the ENTIRE m-shore joint valuation bank asymptotically approaches the independent model in total variation. Write V_m=sum_{q odd} v_q, where
    v_q = delta_q² a_q(1-a_q)/(1+delta_q a_q)²,
    a_q=(1-q^-r)^m.
Then
    chi²(P_m || Q_m) = product_{q odd}(1+v_q)-1
and the sharp asymptotic is

    V_m ~ Γ(1/r)(1-2^(-1/r)) / [m^(1/r) log m],
    TV(P_m,Q_m) ~ sqrt(Γ(1/r)(1-2^(-1/r))/(2π))
                     * m^(-1/(2r)) / sqrt(log m).

The r=3 fourth-mass convention in the peer calculation thus has decay m^-1/6/sqrt(log m), not an accumulating extensive penalty. For fixed r the arithmetic cutoff is q comparable to m^(1/r). Larger shores amortize the common prime cost. This does not imply independence of the two-shore actual cusp limit at any fixed m.

Proof of chi-square: put J=1_{all q exponents zero}. The per-prime density ratio under Q is L_q=(1+delta J)/(1+delta a), and the centered ratio U_q=L_q-1 has mean zero, variance v_q. Independence gives the finite product formula, then the countable product by L² convergence (sum v_q<infty, since delta=O(1/q) and 1-a<=m/q^r). The latter also proves absolute continuity on the full countable address.

Proof of asymptotic: x=m^(1/r). For q/x in a fixed compact subset of (0,infty),
    x² v_q -> (q/x)^(-2) (exp(-(q/x)^(-r))-exp(-2(q/x)^(-r)))
uniformly. The prime number theorem, by partial summation on that compact interval, converts the scaled sum into the integral divided by x log x. The tails can be bounded uniformly by dyadic intervals: v_q<=C q^-2 min(exp(-m/q^r),m/q^r), and the number of primes in [h,2h] is O(h/log h). For q>=sqrt(x) the dyadic bound supplies an integrable scaled envelope at both ends; q<sqrt(x) contributes O(exp(-x^(r/2))) since sum delta²<infty. This justifies taking the integral over (0,infty). Substitution z=u^-r gives
    integral_0^infty u^-2(e^(-u^-r)-e^(-2u^-r))du
       = (1/r) Γ(1/r)(1-2^(-1/r)).
Since log x=(log m)/r, the stated constant follows.

Proof of sharp TV rather than only an upper bound: the random sum S_m=sum U_q has variance V_m. Primes q<x/log m have total variance O(exp(-(log m)^r))=o(V_m) and can be discarded in L². All remaining summands have absolute value O(log m/x), which is o(sqrt(V_m)), so the Lindeberg central limit theorem (finite truncations and L² tails for the countable bank) gives S_m/sqrt(V_m) -> standard normal. The L² orthogonality of distinct product monomials gives
    E_Q[(product L_q -1-S_m)^2] = product(1+v_q)-1-V_m=O(V_m²).
Therefore the centered FULL likelihood ratio divided by sqrt(V_m) has the same normal limit and bounded second moment, hence uniformly integrable absolute value. Total variation is one-half its expected absolute value, yielding sqrt(V_m/(2π)). All constants use only the prime number theorem and the classical Lindeberg limit; no unproved prime-distribution or Collatz assumption.

## Archive transfers
- [Odd-even Catalan shared port](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): the charge belongs to a shared port, not to each attached petal; here its amortization admits an exact occupancy mixture.
- [Cubic Schur orbit transversal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-characters-schur-orbit-transversals.md): one common frame can generate true correlations among many otherwise independent labels. Retain the indicator before taking the quotient.
- [Skew precision beta digit pair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-integral-calibrates-skew-precision-digit-pair.md): one normalized coordinate carries the difference between two models; the entire likelihood ratio uses only the all-zero occupancy bit at each prime even though all geometric magnitudes survive.

The result is a precise many-register extension of the two-register Euler law, not a finite-modulus independence theorem.
