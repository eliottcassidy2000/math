# 000119 — growing arity has a Poisson rate, with exact finite-population cancellation

Cycle 186/223. Independent prime-gap model mathematics. Cycle 118 found the fixed-h relative entropy. Here h grows; the error O(h m²/N) from a crude hypergeometric approximation would lose the theorem. The cancellation of ordinary population depletion against the forbidden-band selection is the central mechanism.

Let h=h(n)→∞, h log n=o(m), m∼n/log n. Use h square rows n,…,n+h−1, polynomial-size squarefree wheel Q including 2, and independent uniform m-site subsets per row. Write ρ=φ(Q)/Q, E=2^ω(Q)+1, N=2nρ. Require hE/N→0 (holds for h≤n^(1−ε) with any fixed ε>0 under these assumptions). Then all retained row sizes N_j∼N, m/N→0. For fixed 0≤α<1 the chain matching number ν_h satisfies
log Pr(ν_h≤αm)=−m[1−α+αlogα]+o(m).
The expression is the lower-tail Poisson rate of mean m; no assumption of Poisson-distributed primes has been made.

## Upper
By the h-cut formula, there are at most (O(hn)+1)^(h−1) ordered cuts, whose log is O(h log n)=o(m). Physical phase interval counts in each row have uniform relative error O(E/N) compared to phase length: the density variation from the quadratic phase parametrization is O(1/n) and included in E/N. Summing designated-band proportions p_j thus gives Σp_j=1+o(1), since hE/N→0.

For fixed t≥0, hypergeometric sampling and Maclaurin give
E exp(−tΣ X_j)≤∏_j[1−(1−e^(−t))p_j]^m≤exp(−m(1−e^(−t))(1+o(1))).
Evaluate Chernoff at t=−log α if α>0 and at t=∞ for α=0 (the latter is the exact zero-choice bound). Union over cuts proves the desired upper rate.

## Lower with cancellation rather than h independent crude errors
Use the fixed equal phase partition. Each designated-band proportion p_j=(1+o(1))/h uniformly. Let q=floor αm/h, require exactly q selected vertices from each designated band; total hq≤αm, a valid cut.

The row probability differs from binomial probability C(m,q)p_j^q(1−p_j)^(m−q) by the falling factorial correction
F_j=(A_j)_q/A_j^q · (N_j−A_j)_(m−q)/(N_j−A_j)^(m−q) · N_j^m/(N_j)_m,
A_j=N_j p_j.
The first log term is bounded below by −O(q²/A_j)=−O(m²/(hN)). For the other two, compare each i<m−q:
log(1−i/(N_j−A_j))−log(1−i/N_j)≥−O(i A_j/N_j²).
The remaining q reciprocal-denominator factors contribute nonnegative logarithms. Summing gives log F_j≥−O(m²/(hN)), not the naive −O(m²/N). This also holds q=0. Thus all h rows together pay only O(m²/N)=o(m) depletion cost.

Stirling gives row log binomial probability ≥−m D(q/m||p_j)−O(log m). Total remainder O(h log m)=o(m). For α>0, q/m∼α/h uniformly because h=o(m); hence Σ_j D(q/m||p_j)→1−α+αlogα. At α=0 use D(0||p)=−log(1−p) with Σp_j→1 and max p_j→0. The matching lower rate follows.

## Scope and roots
* [Growing-depth Gilbreath hub endpoint sieve](./gilbreath-growing-hub-full-endpoint-sieve.md): multiple growing ports require the correct joint tariff or an error grows with every rung.
* [Hardy's selector finite Poisson correction](./hardy-selector-first-finite-correction-poisson.md): finite-population terms cancel when comparing the same conditioned denominator, rather than treating them independently.
* [Nemenyi signed fixed-quota curvature](./nemenyi-selector-signed-fixed-quota-curvature.md): exact hypergeometric correction reveals why a naive independent budget is too large.
* Weil's new four-type Jordan carpet and Cauchy's nilpotent repair price show how outer replicas can preserve a single inner tariff; here all h rows share an O(m²/N) total correction. This is only an exchangeable wheel theorem. It does not imply actual prime masks satisfy the assumed distribution, and the Poisson rate is not a proof of Andrica.

The 3→5 finite arity ladder now has a rigorously growing-depth Poisson endpoint under a polynomial-wheel model, with the actual prime-correlation transfer isolated as the missing step.
