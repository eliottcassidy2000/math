# Critical Green energy has a non-degenerate conductor-limit law

Fix a>1/2. Let q tend to infinity through odd primes, and choose a nonprincipal character uniformly modulo q. Let Y tend to infinity with Y<=q^(1/2-epsilon) for some fixed epsilon>0. For the critical Green innovations b_i(chi;1/2), the variable sum_{i<=Y}|b_i|^2/log Y converges in distribution to the nonnegative random series
\[
Z_a=\sum_{(d,e)=1}
\frac{\mu(d)\mu(e)\,\kappa(de)}{\sqrt{de}}
\left(\frac{\min(d,e)}{\max(d,e)}\right)^a
U(d)\overline{U(e)},\qquad
\kappa(D)=\frac1{\zeta(2)}\prod_{p\mid D}\frac p{p+1}.
\]
Here U is completely multiplicative, with independent uniform unit-circle values at the primes. The series converges in L2. In particular the previous mean (6/pi^2) log Y is not a concentration statement: E Z_a=1/zeta(2), and its variance is strictly positive from the two ratios 1:2 and 2:1 alone. As a tends to infinity, Z_a tends in L2 to 1/zeta(2); the greater log separation then really suppresses the ratio resonances.

## Exact ratio decomposition and limiting coefficients

Truncate the two number sums at N>=Y. The innovation prefactor squared is i^(2a)-(i-1)^(2a), and summing these prefactors up to min(Y,n,m) gives its 2a-th power. Write n=kd, m=ke with coprime d,e. The resulting coefficient of chi(d) conjugate chi(e) is exactly
\[
C_{d,e}=\frac{\mu(d)\mu(e)}{(de)^{a+1/2}}
   \sum_{\substack{k\le N/\max(d,e)\\(k,de)=1}}
   \frac{\mu(k)^2\min(Y,k\min(d,e))^{2a}}{k^{2a+1}} .
\]
The positive squarefree count with the fixed exclusions (k,de)=1 has density kappa(de), by square-divisor inversion and the finite residue exclusion. Divide by log Y and let N/Y tend to infinity: for fixed d,e the initial harmonic sum gives exactly the coefficient in Z_a, and the remaining capped tail is O_{a,d,e}(1) before division.

Uniformly the normalized coefficients are bounded by a constant times (min/max)^a/sqrt(de), by splitting at k=Y/min(d,e); this bound also applies when min(d,e)>Y. Their squared bound sums over d,e, since summing d<=e costs O(e^-2). Distinct reduced ratios give distinct orthogonal monomials in independent prime-circle variables, which proves L2 convergence of the series. The limit is nonnegative because its truncated-energy approximants in the independent model are nonnegative. Its mean is the d=e=1 term, and the variance is the sum of off-diagonal squared coefficients. For a growing, each off-diagonal coefficient decays and squared domination at any fixed a>1/2 applies.

## Transfer to actual characters without assuming randomness

Choose N=floor(q^(1/2-epsilon/2)). Distinct reduced ratios d/e at most N in numerator and denominator are orthogonal under averaging over all characters modulo q: if the ratio residues match, the cross product difference is divisible by q and strictly smaller than q in magnitude. Thus the error from throwing out every ratio with max(d,e)>D is bounded in L2, uniformly, by the tail of the same square-summable coefficient majorant. For every fixed finite ratio bank, the characters converge in law to the independent prime-circle model. Indeed any fixed mixed moment is exactly zero unless its fixed numerator and denominator are congruent modulo q, which for all sufficiently large q is equivalent to equality; these are the joint Haar moments. Taking D to infinity proves the truncated law.

For the omitted n>N tail, the diagonal character average of its squared sum is O_a(N^-2a), and its unequal congruence pairs contribute O_a(q^-a-1/2 N^(1/2-a)), by summing the shifts n+jq absolutely. Multiplying by the summed prefactors Y^(2a) gives expected total omitted energy o(1) because Y/N tends to zero. The energy difference has mean absolute value at most this term plus twice its square-root product with the expected truncated energy O(log Y). Dividing by log Y makes the difference vanish in probability. Omitting the principal character changes the empirical law by O(1/q) in total variation. This concludes the conductor limit.

The restriction Y<q^(1/2-epsilon) is used to make the ratio bank alias-free in its second moment; we do not assert the same law up to the full mean window Y<=q.
