# The odd-prime cost of a simplex digit

[The binary construction](README.md) puts every dyadic residue into one simplex term. An odd prime can change the exact budget dramatically. Here “budget modulo \(M\)” means the smallest \(k\) that can reach every residue using \(k\) positive simplex terms \(\binom{x}{d}\) with \(x\ge d\). A zero **residue** is available for padding; its positive integer representative need not be zero.

## Three dimensions immediately below a prime

For every odd prime \(p\ge5\) and power \(p^t,\ t\ge1\), the exact budgets are
\[
\begin{array}{c|c|c}
d& t=1 & t\ge2\\ \hline
p-3 &\lceil p/3\rceil &\lceil p/3\rceil\\
p-2 &(p-1)/2 &(p-1)/2\\
p-1 &p-1 &p
\end{array}
\]
The reductions below use \(d<p\), so all coefficients are \(p\)-integral. The roots \(0,\ldots,d-1\) are simple. At the index \(d\) the value is one and its derivative modulo \(p\) is \(H_d=\sum_{j=1}^d 1/j\). At \(d=p-3,p-2,p-1\) these harmonic sums are \(3/2,1,0\) respectively, by pairing inverses in \(H_{p-1}\).

* **\(d=p-3\):** the image is \(\{0,1,-2\}\), and 0 and 1 have regular preimages. The integer \(k\)-fold sumset of these three representatives, for \(k\ge1\), is the interval \([-2k,k]\) minus \(-2k+1\), as is seen by fixing the count of \(-2\)'s. It has size \(3k\), proving necessity. If \(k=\lceil p/3\rceil\), the subinterval \([-2k+2,k]\) already has at least \(p\) entries. Each is representable without using all \(k\) copies of \(-2\), so at least one term has a regular preimage. Lift that term, keeping the others fixed.
* **\(d=p-2\):** the image is \(\{0,1,-1\}\). All three values have a regular preimage; for \(-1\), use the odd-degree reflection \(\binom{d-1-x}{d}=-\binom{x}{d}\). The \(k\)-fold integer sumset is \([-k,k]\), giving the exact budget and a regular lift at every power.
* **\(d=p-1\):** the image is \(\{0,1\}\). With \(p-1\) terms, a target congruent to \(-1\) needs all \(p-1\) entries to be 1 modulo \(p\). Each of their indices is \(-1\bmod p\), and each term is then 1 modulo \(p^2\) because its derivative is 0 modulo \(p\). Thus only one of the \(p\) residues above \(-1\bmod p\) can be hit at that budget. With \(p\) terms there is always room for one regular zero, which then lifts the target.

All modular indices may be replaced by sufficiently large positive representatives. At \(p=59\) the three rows correspond to dimensions 56, 57 and 58. In particular, dimension 57 takes exactly **29 terms** modulo every positive power of 59, and all integer targets congruent to \(29\) or \(-29\) modulo 59 need at least 29 terms. These targets include
\[
2^k\quad(k\equiv28,57\bmod58),\qquad
F_n\quad(n\equiv11,26,32,47\bmod58),
\]
where \(F_0=0,F_1=1\). The short replay verifies the exact period 58 in each case (for Fibonacci, use the pair state \((F_n,F_{n+1})\)), and gives all obstructed phases in a period. This is independent of the exact rank-169 integer witness in the previous note.

## Digit charts and mixing primes

For any prime \(p\), let \(P=p^a\le d<pP\), write \(d=eP+b\) with \(1\le e<p\), \(0\le b<P\), and choose \(b\le r<P\) with \(\binom rb\not\equiv0\bmod p\). On the index chart \(x=r+Pu\), the polynomial \(Q(u)=\binom{r+Pu}{d}\) has \(p\)-integral coefficients and reduces to
\[
Q(u)\equiv \binom rb\binom ue\bmod p
\]
as a polynomial over \(\mathbb F_p\). Indeed the factors indexed by \(j=r+iP\), \(0\le i<e\), contain \((u)_e\); all other factors, after pulling out their constant, are \(1+Pu/(r-j)\) with their linear coefficients divisible by \(p\). The combined constant multiplying \((u)_e\) is a unit, as is seen at \(u=e\). The coefficient identity \((1+z)^{r+eP}\equiv(1+z)^r(1+z^P)^e\bmod p\) gives \(Q(e)\equiv\binom rb\), fixing the coefficient. A regular output on any chart lifts to all target residues above it. In particular \(e=1\) gives a one-term budget, and output zero always has a regular chart preimage at \(u=0\).

The index period modulo \(p^t\) divides \(p^{t+a}\): expand Vandermonde at this shift and use \(v_p\binom{p^{t+a}}j=t+a-v_p(j)\ge t\) for \(1\le j\le d\). This makes the finite image tests exhaustive, and lets CRT mix the primes **slot by slot**. For any mixed modulus the exact budget is the maximum of the prime-power budgets: pad the local solutions with positive terms of zero residue, then use CRT on each slot's index and choose positive representatives. The opposite inequality is projection.

### Exact budgets on the small primes

For dimension 57 and moduli supported on primes through 59, the budget is 29 if 59 divides the modulus, otherwise 2 if **19 or 27** divides it, otherwise 1. For dimension 7 and moduli supported on primes through 11, the budget is 2 if **9 or 11** divides it, otherwise 1. For the full finite check, see [local-replay.js](local-replay.js); the lifting logic is:

* At \(p=3\), for either dimension every base residue modulo 3 exists by direct image enumeration. Use one fixed term for its residue, then lift a second term at a regular zero on a chart. The exact one-term cutoff comes from full images: dimension 7 has full image modulo 3 but misses 2,4,5,7 modulo 9; dimension 57 has full image modulo 9 but misses **5 and 22** modulo 27.
* At \(d=57,\ p=19\) there are 13 base outputs, all regular. Their twofold sumset is the entire field by cardinality.
* At \(d=7,\ p=11\) the full base image is \(\{0,\pm1,\pm3\}\); the regular outputs are \(\{0,\pm3\}\). The sum of these sets is the entire field, so one of the two terms can always lift.
* At all other listed primes except 59, the union of the regular chart images is the full field (or \(e=1\) directly).

These exact local budgets do not say that small nonnegative indices are available at any given height, and do not prove the global simplex orders.
