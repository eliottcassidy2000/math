# Thin prime shifts control the number of holes in polynomial patterns

2026-12-11. Euler's polynomial-pattern extension of [the progression sieve](gauss_erdos32_prime_shift_linear_local_gap_20261211.md) forces a hit somewhere in a length-log X pattern. The arbitrary-target entropy count gives a stronger conclusion: one bank leaves only a bounded number of *indices* uncovered in such a pattern. It also permits moving coefficient content if its prime-pair factor is controlled.

Fix a degree bound d and a nondecreasing F with 1≤F(X)≤log X eventually. Let L=log X and F₀=F(X^(2/3)). There is a bank A(X)=O_d(F(X)log X) such that for every nonconstant integral polynomial f of degree at most d, with f(1),...,f(ceil L) all in [X,2X], the number of indices i for which f(i) is uncovered is

    O_d(L · S(g)/F₀),
    g=gcd of the nonconstant coefficients,
    S(g)=product_(p|g, p>2)(1+1/(p−2)).

Include an additive absolute constant if this expression is below one. A subset of C_d L S(g)/F₀ indices in one shell has Ω_d(L) distinct shifts hitting at least one of its values. The estimate is substantive when F₀ is large compared with S(g). Repeated values cause at most d-fold multiplicity. For primitive polynomials and a power-log bank O(log^(1+α) X), only O(log^(1−α) X) of the log X indices can be missed. The content itself may be arbitrarily large; its support factor, not its size, is what enters the bound.

## Pair-correlation row bound

Write f(t)=f(0)+g h(t) with primitive nonconstant coefficient vector for h. The prime-pair sieve factor satisfies S(f(i)−f(j))≤S(g)S(h(i)−h(j)) for distinct values. Euler's CRT argument, uniformly for each fixed i and M=ceil L, gives

    sum_(j≤M : h(i)≠h(j)) S(h(i)−h(j)) = O_d(M).

Indeed for every prime the congruence h(j)=h(i) has at most d roots (a primitive coefficient vector stays nonconstant modulo p). Expand the positive squarefree divisor weights for primes p≤sqrt M, then use the CRT bound d^ω(q)(M/q+1). The main series converges, and the rounding contribution is O_d((log M)^C)=o(M). Remaining primes contribute a bounded factor: up to L² use the Mertens ratio from sqrt M, and above L² use the bound on product of the prime divisors of a nonzero difference (at most X^O(1)). This proves the row bound without requiring any distribution of individual prime differences.

Now take any Y indices, not necessarily consecutive or a progression among the indices. For one random shift let Z be their number of prime hits, counted with repetitions. The short-interval prime input gives EZ≍Y/L. Equal-value pairs contribute O_d(Y/L), and the displayed row sum bounds the rest by O_d(Y S(g) M/L²). Consequently Pr(Z>0)≳_d Y/[L S(g)] by the first and second moments.

## Subsets fit the same entropy budget

In a shell use K=B_d L F(X^(2/3)) shifts as usual. Restrict on each pattern to test subsets of Y=ceil(C_d L S(g)/F₀) indices, whenever this is no larger than the shell piece. The expected successes are Ω_d(B_d L), and Chernoff bounds their failure exponentially in L. The number of integral polynomials under consideration is X^O(d), since the first d+1 values fix the polynomial, and the number of all index subsets is only 2^ceil(L). Thus a larger fixed constant B_d suffices for a single bank to pass all subpattern tests simultaneously. If the X interval meets two shells, group the uncovered indices by their value's shell and use the same test on either group, increasing constants. Choosing distinct shifts and summing the shell budgets proceeds as before. The result does not exclude isolated holes or prove Erdős #32.
