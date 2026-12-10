# Exact shared-address collisions for a tuple of translated integers

December 10, 2026. Extends Euler's independent-versus-shifted two-point calculation to any finite tuple. The correct local object is the first split of a p-adic cluster. Pairwise possibilities do not suffice, even for three translates.

Fix distinct integer offsets \(H=\{0,h_2,\ldots,h_k\}\), \(k\ge2\), and \(g=\gcd(|h_2|,\ldots,|h_k|)\). For each prime \(q\le N\), observe the capped valuation \(\min(v_q(m+h),\lfloor\log_q N\rfloor)\). The density below is natural density in \(m\) for fixed \(N\), before \(N\to\infty\) (ignore finitely many zero or nonpositive inputs). Let \(\nu_q(K)\) count distinct residues of the offset set \(K\) modulo \(q\), and write
\[
 \mathfrak S(K)=\prod_q\frac{1-\nu_q(K)/q}{(1-1/q)^k}
\]
for the ordinary \(k\)-tuple singular series. Then the collision probability \(P_H(N)\) of all \(k\) addresses agreeing obeys
\[
 (\log N)^k P_H(N)\ \longrightarrow\
 e^{-k\gamma}\sum_{D\mid g}\frac{\mathfrak S(H/D)}{D}.
\]
If the constant is positive, the common address converges in distribution on divisors \(D\mid g\) to the weights proportional to \(\mathfrak S(H/D)/D\). If the constant is zero the collision event is already impossible once \(N\) is large enough. No assertion that the sifted translates are prime is used.

## Exact decomposition and the first split

Take \(N\) so large that every capped depth at a prime dividing \(g\) exceeds its valuation in \(g\), and every prime divisor of \(g\) is included. Any shared valuation must then be at most \(v_q(g)\), since a greater one would force every offset divisible by \(q^{v_q(g)+1}\). At \(q\nmid g\) each shared valuation is zero (for observed primes). Thus the common address is a divisor \(D\) of \(g\). For a fixed such \(D\), \(h=0\) forces \(m=D u\). All shared valuations are exactly those of \(D\) precisely when, for every prime \(q\le N\), the residue of \(u\) avoids all \(-h/D\), \(h\in H\), modulo \(q\). The CRT therefore gives the **exact** natural density
\[
 \Pr(\text{all agree and common address }D)
   =\frac1D\prod_{q\le N}(1-\nu_q(H/D)/q).
\]
For all but finitely many primes \(\nu_q(H/D)=k\), giving absolute convergence of the normalized nonzero product. Mertens' product formula gives the limit and the weights.

Equivalently fix a prime and set \(a=v_q(g)\). In the depth-\(a\) p-adic ball containing all translated offsets, let \(b=\nu_q(H/q^a)\) be the number of occupied children at depth \(a+1\). For common valuation \(r<a\) the allowed mass is \(q^{-r}(1-1/q)\), since all offsets have the same child at that level. At \(r=a\) the allowed mass is \(q^{-a}(1-b/q)\), and higher \(r\) is impossible. The sum is \(1-b/q^{a+1}\). These are independent across the finitely many observed primes under natural density. The relation is not a collection of pair signs: it asks whether the whole occupied child set leaves an available child.

For \(H=\{0,2,4\}\), every pair has a positive agreement density at every finite cutoff: all pair differences are even, and no prime \(q>2\) can exhaust its children with only two offsets. The triple is impossible as soon as prime 3 is observed, because its three offsets exhaust the children at the first split. So a nonzero pairwise agreement matrix need not lift even to one triple. This is an exact local obstruction, not a numerical analogy with a Gram determinant.

## Independent comparison

For \(k\) independent integers, the local uncapped agreement mass is instead
\[
 \sum_{r\ge0}(1-1/q)^k q^{-kr}=\frac{(1-1/q)^k}{1-q^{-k}}.
\]
Capping at \(L=\lfloor\log_q N\rfloor\) changes the local factor by \(O_k(q^{-kL-1})\) relatively: the collapsed tail contributes \(q^{-kL}\) in place of its uncapped mass \(q^{-kL}(1-1/q)^k/(1-q^{-k})\). Summing these errors gives \(o(1)\): each tends to zero for fixed \(q\) and is bounded by \(O_k(q^{-k-1})\), summable. Hence the independent match probability is asymptotic to \(e^{-k\gamma}\zeta(k)/(\log N)^k\), and the shared address has limiting probabilities \(1/(\zeta(k)D^k)\) on all positive integers. Indeed after conditioning, each fixed prime's common exponent tends to a geometric law with ratio \(q^{-k}\), and primes beyond a cutoff appear in the conditional shared address with probability at most \(O_k(\sum_{q>Q}q^{-k})\); capped and uncapped exponents at small primes differ only on vanishing tails. Thus the independent and shifted observations are distinguishable by their shared registers, not just their total match rates.
