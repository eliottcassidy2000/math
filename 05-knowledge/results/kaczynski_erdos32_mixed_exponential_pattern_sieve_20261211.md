# Thin prime shifts cover genuinely mixed exponential clocks

2026-12-11. Euler's moving orbit argument covers polynomials in one power and Laurent-polynomial readings of a fixed Fibonacci or Pell unit. A common Laurent parameter is not needed. The same prime-shift budget handles **sums of several unrelated fixed exponentials**, with moving coefficients, by differencing the modular zero set.

Fix distinct positive real algebraic integers λ₁,...,λ_s, none equal to 1, in a fixed real number field. Consider

    f(j)=c₀+sum_(i=1)^s c_i λ_i^j

with moving field coefficients, at least one nonconstant term, and with the first M+1 values integers in [X,2X], where M=ceil(log X). Let

    g = gcd(f(1)−f(0), ..., f(s)−f(0)),   S(g)=prod_(p|g,p>2)(1+1/(p−2)).

This g is nonzero by the Vandermonde matrix on the fixed roots and 1. Given any nondecreasing 1≤F(X)≤log X, one bank of shifts of size O(F(X)log X) up to X leaves at most

    O(1 + (log X) S(g)/F(X^(2/3)))

uncovered indices in every such pattern. The constants depend only on the fixed bases. The bank may serve a finite union of base families simultaneously. This covers, for example, moving combinations of 2^j and 3^j, or sums from Fibonacci and Pell on a common parity rail, not just polynomials in a single unit. Isolated holes and Erdős #32 remain open.

## A modular zero estimate without one common parameter

For p outside a fixed finite set reduce at any prime ideal above p. Away from the prime divisors of the fixed Vandermonde denominator, the coefficients are integral locally because they solve the system from the integer samples at 0,...,s. Away also from g at least one nonconstant coefficient remains nonzero: otherwise the first s+1 values agree modulo p. Exclude primes where a base vanishes or two fixed roots coalesce. Include root 1 among the fixed roots and let T(p) be the minimum order of a quotient of two distinct roots in the chosen residue field.

For any comparison value f(i), the nonzero power sum f(j)−f(i) has at most C U^(1−ε) zeros in a block of U≤T(p) consecutive indices, where ε>0 depends only on s. Here is a proof uniform in all coefficients. One nonzero term never vanishes, and two terms have at most one zero in the block by their quotient order. With r≥3 active terms, for h∈[1,U−1] any pair of zeros j,j+h gives a zero of

    G(j+h) − λ₀^h G(j),

where λ₀ is one of the active roots. This removes one term and retains every other active term, because no quotient has order as small as h. By induction each h supplies O(U^(1−ε_old)) pairs. Summing over h bounds the square of the zero count by O(U^(2−ε_old)), halving the exponent saving. Use consecutive blocks with U=min(M,T(p)): the full row has at most O(M/U^ε) collisions modulo p. Over the real numbers, exact equality f(i)=f(j) occurs for only O_s(1) indices: factor out the smallest positive base and differentiate the real-variable power sum, then induct by Rolle. Thus actual equal values pose no multiplicity problem.

## Slow ratios cost a bounded reciprocal budget

Every rational prime with T(p)≤T divides some nonzero norm of λ_i^h−λ_j^h, for a fixed pair of roots and h≤T. The product of these norms has log-size O(T²): each fixed norm has logarithm O(h), and the roots are positive and distinct so the differences are never identically zero. By splitting the primes at T³ and using Mertens below and the product bound above, the Euler product of factors (1+C/p) over slow primes is O((log(2T))^C).

Expand the positive squarefree weights in the upper prime-pair sieve over p≤sqrt M. For any divisor term choose the factor with the *largest* T(p), and use its modular zero bound rather than multiplying collision densities. Dyadic summation of the slow-prime Euler product gives

    sum_q [C^ω(q)/q] / max_(p|q) T(p)^ε < infinity.

In the actual truncated estimate min(M,max T(p)) replaces max T(p); the part with clocks beyond M costs only M^(−ε) times a polylogarithmic product over p≤sqrt M. As in Euler's argument the primes above sqrt M in a nonzero integer difference contribute a bounded factor (split at (log X)²). The fixed bad primes cost an absolute factor, and primes dividing g cost at most S(g) by submultiplicativity. This proves the uniform row bound O(M S(g)) for the summed pair-sieve factor.

## Finish with the same shell bank, including arbitrary subpatterns

For Y chosen indices, the first moment of prime hits from one trial shift is comparable to Y/log X. The row bound and the O(1) equality multiplicity give second moment O(Y S(g)/log X). Thus the hit probability is Ω(Y/[S(g)log X]). At Y a large fixed multiple of L S(g)/F₀, B L F₀ sampled shifts have Ω(BL) expected distinct hits (duplicates are excluded as in the existing shell proof). Chernoff bounds failure exponentially in L. Moving coefficients do not inflate the entropy: the first s+1 integer values uniquely determine the pattern, and there are at most 2^(M+1) index subsets. This is the same exp(O(L)) union bound and geometric shell budget as in [the polynomial subpattern result](kaczynski_erdos32_polynomial_subpatterns_hole_budget_20261211.md).
