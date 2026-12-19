# A whole-block sieve on the large cubic core in Erdős #935(iii)

For fixed k≥2 and η>0, the number of starts n≤X whose powerful part B₂(∏_(0≤j<k)(n+j)) is at least η times that product is
```
O_(k,η)( X^(2/5) / (log(2X))^((4k−3)/5) ).
```
For triples the logarithmic saving is 9/5. This is unconditional and counts fixed-fraction outliers, not their eventual disappearance.

## Use every other term when one core is large

Work on X≤n≤2X. Write n+i=q_i a_i² b_i³, where q_i contains exactly the prime factors of valuation one and b_i the squarefree factors of odd valuation at least three. If p≥k, it occurs in at most one term. Therefore every q_i divides a product of the exponent-one primes of the full block times ∏_(p<k)p, and each q_i lies in a fixed finite set depending on k and η. Choose a fixed cutoff P₀ greater than k, 3, and every prime in that cofactor bank. For p>P₀, no term in an exceptional block can have valuation exactly one at p.

If b_i exceeds X^(1/4) for some i, dropping all other requirements costs O_(k,η)(sqrt(X) ∑_(b>X^(1/4)) b^(−3/2))=O(X^(3/8)). Otherwise, when B≤b_i≤X^(1/4), use dyadic slices b_i∈[D,2D) and cover 1≤a_i≤A=ceil(C sqrt(X)/D^(3/2)). Fix i and q=q_i. In this rectangle sieve the k−1 neighbors
```
q a² b³ + j − i,   j in {0,…,k−1} excluding i.
```
At p>P₀ the excluded events are disjoint, since the offsets have distinct nonzero residues. For one offset, the mod-p vanishing equation has p−1 unit solutions: on (F_p^*)² the map (a,b)→a²b³ is onto, for example using exponents (−1,1). The derivative in a is nonzero there. Thus a mod-p solution has p² lifts mod p² of which p still vanish mod p². The combined forbidden density mod p² is exactly
```
g(p) = (k−1)p(p−1)² / p⁴ = (k−1)/p + O_k(p^(−2)).
```
The valuation-one condition, not divisibility alone, is essential.

For clarity the elementary Selberg-sieve error is given here. Set z=X^(1/1000) and take squarefree d≤z on this prime bank. Use g(d)=∏g(p) and h(d)=∏g(p)/(1−g(p)). For l=[d,e], simultaneous exclusion at all primes of l has g(l)l⁴ residue pairs mod l² by CRT. Counting these in the rectangle gives main term AD g(l) and error O(l²(A+D)+l⁴), since there are at most l⁴ classes and the error per class is O((A+D)/l²+1). For weights λ with λ₁=1, write u_l=∑_(l|d)g(d)λ_d. The main quadratic form is ∑u_l²/h(l), by g([d,e])=g(d)g(e)/g(gcd(d,e)) and 1/g(s)=∑_(l|s)1/h(l). Take u_l=μ(l)h(l)/G, G=∑_(l≤z)h(l) on the bank. Inversion gives λ₁=1 and |λ_d|≤1/g(d)≤d². Thus the number passing is at most AD/G+O(z^10(A+D)+z^14).

Here G≫(log z)^(k−1). One proof uses the Euler product for primes up to w=z^c for small fixed c. The weighted random squarefree divisor of that product includes p independently with probability h(p)/(1+h(p))=g(p). Its expected log is O_k(log w), by Chebyshev summation, so at least half the mass has divisor ≤z for c sufficiently small. Mertens' prime sum gives the full mass ∏_(p≤w)(1+h(p)) ≍_(k,P₀)(log w)^(k−1). In the intended range B≈X^(1/5) up to powers of log, both sides of the rectangle exceed X^(1/9) for large X. Thus the displayed error is negligible relative to AD/(log X)^(k−1). Summing dyadic D≥B gives the large-core bound
```
O_(k,η)( sqrt(X/B)/(log X)^(k−1) + X^(3/8) ).
```

## Balance against the small-core pair sieve

If both b₀,b₁≤B, [Hardy's small-core residue sieve](https://github.com/eliottcassidy2000/math/blob/c9ded19935401a26f442403c74f37f9df6837746/research/hardy-erdos935-pell-core-pair-sieve.md) gives O(B²/log B) possible label pairs, counting bounded q₀,q₁. Each pair determines at most one start on the dyadic interval. Indeed, for coefficients A₀=q₀b₀³ and A₁=q₁b₁³, two positive solutions would have the ratio of their values sqrt(n+1)+sqrt(n) equal to an integral expression u+v sqrt(A₀A₁) of norm 1 by multiplying by the conjugate inverse. If the ratio exceeds 1 then its integral trace is at least 4 and the ratio is at least 2+sqrt(3). The dyadic interval allows ratio at most sqrt(2). This is the one-orbit spacing mechanism, not a claim of uniqueness on the entire line.

Use B=X^(1/5)/(log X)^(2(k−2)/5). The two terms are balanced, giving the stated exponent. Dyadic summation yields the same bound for n≤X. It is the large-core term, previously counted without neighbors, that uses the genuine third term and further terms. The [Gilbreath shifted prime-wheel sidecar](https://github.com/eliottcassidy2000/math/blob/347eb6682cc84a89f6bd6633b578a0d0f4ecafcd/research/erdos-gilbreath-all-degree-admissible-unit-launch.md) suggests retaining each offset separately; here the prohibited residue event is valuation exactly one, rather than a vanishing prime residue.

Local density checked directly on 457 boards: p in {3,5,7,11,13,17,19}; 2≤k≤min(6,p); q in {1,2,3,5} prime to p; all 0≤i<k. Enumerate a,b mod p² and mark if any neighbor vanishes mod p but not p². This is a replay of the local factor, not the analytic sieve estimate or a pointwise certificate.
