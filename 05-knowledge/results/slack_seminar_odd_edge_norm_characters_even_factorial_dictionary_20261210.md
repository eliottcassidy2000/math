# All odd edge norm characters are even-factorial characters

For every $n\ge1$, center the order-$(2n+1)$ edge polynomial by $u=m+n+1$ and write it as $Q_n(u^2)$. Its leading coefficient, before making it monic, is $2^{2n}/(2n)!$, from the last term of the defining binomial sum. Its value at $u=0$ is exactly $(-1)^n$:
\[
 P_{2n+1}(-n-1)=\sum_{r=0}^{2n}2^r\binom{-n-1+r}{r}
 =\sum_{r=0}^{n}(-2)^r\binom nr=(-1)^n .
\]
The middle identity uses the generalized binomial convention (the terms past $n$ are zero). Equivalently extract the coefficient of $t^{2n}$ in $(1-2t)^n/(1-t)$. Therefore the product of the $n$ unsigned roots is $(2n)!/2^{2n}$, giving the universal square class
\[
 [\,\operatorname{Norm\ bit}(2n+1)\,]=[(2n)!].
\]
This does not assume the signed Galois group is full. When the signed group is full, this is exactly its total sign-flip character. At good odd primes the character reads the Legendre symbol of $(2n)!$.

Consequently the entire dependency ledger of these norm characters can be read without computing any discriminants. The first $N$ norm square classes span **exactly** the prime square classes for primes $\ell\le2N$. Containment follows from the factorials. For generation, the prime 2 first appears at $n=1$. Every other prime $\ell$ first appears at $n=(\ell+1)/2$, with valuation one; all other factors appearing in that factorial are smaller primes, including all factors of $\ell+1$. Induction isolates that prime's class. Thus there are exactly $N-\pi(2N)$ independent linear relations among the first $N$ norm bits, and the new rungs that increase the rank are precisely the ones where $2n-1$ is prime (as well as $n=1$).

For example the first six norm classes are $2,6,5,70,7,231$. The ninth and eleventh rung product $70\cdot7$ has square class $10$; that explains the correlation with the older square reading. At high rungs, new nonabelian splitting patterns need not bring a new independent norm bit. What may be harder is the separate character coming from the unsigned discriminant and the nonabelian part of the Frobenius class.

Related: [the full signed groups at orders 9, 11 and 13](slack_seminar_edge_rungs_9_11_13_full_signed_galois_groups_20261210.md).
