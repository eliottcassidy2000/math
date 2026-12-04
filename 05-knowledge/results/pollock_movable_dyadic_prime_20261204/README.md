# One movable dyadic scale: polylogarithmic prime search and a sharper exception bound

This strengthens the [two-window result](https://github.com/eliottcassidy2000/math/commit/2ac035b6d042b1a030d74cec9ec3634b5b282f52). It keeps the same forms and the same conditional seven-term cutoff \(e^{531020}\) (or \(e^{525920}\) on \(N\equiv\pm2\bmod5\)); the unconditional every-target cutoff \(e^{938570}\) is also unchanged. The upgrades are the size of the required prime and the number of exceptions to the sufficient test.

## 1. Conditional: only search primes of size O((log N)^8)

Use \([A,B]=[88000,92000]\) or \([75000,78000]\), and the assigned scale residue \(t\), exactly as in the prior proof. Put \(L=\log N\), \(H=\lfloor\log_2 N\rfloor+1\), and let \(0\le r<4\) satisfy \(2^r\equiv t\bmod5\). Choose the **largest** \(k\equiv r\bmod4\), \(k\ge0\), such that
\[
 x=(N/B)^{1/3}2^{-k}\ge H^8 .
\]
This is an integer comparison \(N\ge B2^{3k}H^{24}\). At \(L\ge1000\) the first \(k=r\) works, since \(B2^{3r}<2^{26}\) and \(L-26>24\log(2L)\). Set \(y=(N/A)^{1/3}2^{-k}\). By maximality, \(H^8\le x<16H^8\), and
\[
 1.01x<y<1.03x,\qquad \log y<10\log L .
\]
The ratio bounds are exact cubic comparisons; the logarithm follows from \(H\le2L\) and \(y<2^{13}L^8<L^{10}\). Now search only \(x<p\le y\) with \(p\equiv1\bmod5\) and \((D(N)/p)=-1\). The resulting \(T=2^kp\) fits both the real window and the prescribed residue. No powers of the selected prime are needed in the scale.

For existence under Dirichlet GRH, use the same degree-eight compositum and discriminant bound \(9L\) as before. The Frobenius now acts *trivially* on the fifth roots of unity. In [Grenié–Molteni, Corollary 1.2](https://arxiv.org/abs/1709.07609), at either endpoint the bracket is at most \(9L+8\log y<10L\) (use \(\log x>4\), \(\pi>3\), and \(80\log L<L\)). In the normalized count, the errors together are less than \(21\sqrt x L\). Discarding primes dividing the polynomial discriminant loses fewer than \(40L\) more. Meanwhile the main term is greater than \(x/(1000\log L)\), since \(y-x>x/100\). It beats the errors: \(\sqrt x\ge L^4\) and \(L^3>61000\log L\) for \(L\ge1000\). The fixed quartic and quadratic residue conditions therefore coexist in this much smaller prime window. This is a polynomial-in-bit-length search bound for finding a prime and modular root, not for the subsequent ternary representation.

## 2. Unconditional: O(sqrt X log X) misses across all residues

Now allow all \(k\equiv r\bmod4\), not just the single \(k\) specified under GRH. In a fixed target block \([Y,101Y/100]\) and one residue mod 5, the common prime bands are
\[
 J_k=\left(\frac{(101Y/(100B))^{1/3}}{2^k},\frac{(Y/A)^{1/3}}{2^k}\right].
\]
Each has endpoint ratio bigger than \(1.008\) and less than \(1.03\), both exactly checkable by cubing. The bands have spacing by a factor of 16. Every prime \(p\equiv1\bmod5\) in these bands fits the scale at every target in the block, regardless of the discriminant. As before, the exceptions to the discriminant test occupy at most \((p+3)/2\) residues mod \(p\); the Fourier large sieve weight is at least \(1/2\) for \(p\ge11\).

Take eligible \(p\in[Y^{.26},Y^{.30}]\). There are \(\gg\log Y\) complete bands there, and in each band \([v,cv]\) fixed-modulus prime number theory gives a reciprocal-prime sum \(\gg1/\log v\) for residue 1 mod 5. So the aggregate reciprocal sum is \(\gg1\). For each such \(p\), set \(R=\sqrt Y/p\), and choose one complete band with lower endpoint between \(R/32\) and \(R/2\); the multiplicative 16 spacing gives one, and its upper endpoint is below \(R\). The exponent \(k\) is nonnegative, since \(R\le Y^{.24}\) whereas the largest band is of order \(Y^{1/3}\). That band contains \(\gg R/\log Y\) primes \(q\equiv1\bmod5\). Here \(q<p\), so the products \(pq\le\sqrt Y\) are distinct. Summing their number over \(p\) gives \(\gg\sqrt Y/\log Y\), with product weights at least \(1/4\). In the [arithmetic large sieve](https://doi.org/10.1112/S0025579300004708) the numerator is \(O(Y)\), yielding \(O(\sqrt Y\log Y)\) exceptions on the block. Sum the five classes and the geometric blocks up to \(X\) to obtain \(O(\sqrt X\log X)\).

The improvement is from distributing the larger factor over a logarithmic number of prime bands: it gains a full logarithm in the sieve denominator. This is an asymptotic count for the union of all compatible bands, **not** an unconditional guarantee for the one chosen polylogarithmic band, or for every target. It says nothing about whether any selector miss actually requires more than seven terms.

## 3. Exact integer witness

[witness.js](witness.js) uses the CRT target from the previous packet that misses all 61 fixed prime tests. Its bit length is 458. The movable rule selects \(k=73\) and admits \(p=18283907270250111959041\). The checker verifies primality by Pocklington, the nonsquare discriminant, the exact scale, and the integer endpoint constants. This verifies a prime and scale, not a representation below the analytic threshold. The program also computes the exact prime search endpoints for any supplied decimal target, without taking a real root.
