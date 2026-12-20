# The prime-wheel trim mean across all sublinear scales

The [polylogarithmic prime-wheel mean](https://github.com/eliottcassidy2000/math/commit/6196bc1b92954dfadfeebba6785b0de492aa2f05) and [pointwise large-trim law](https://github.com/eliottcassidy2000/math/commit/3a65117a93532a777fe5005f86787fa12be27e1e) leave an intermediate range. It can be filled unconditionally by averaging the coprimality condition over all shift names *before* summing moduli.

Let \(p\in[X,2X]\) be prime in either lane \(p=3k+j\), \(j=1,2\), set \(r=k+e\), and let \(B_e(r)\) be the upper-wheel number of bad folded displacements, including zero. For **every \(e=e(X)\to\infty\) with \(e=o(X)\)**,
\[
 \mathbb E_{p\in[X,2X],\,p\equiv j\bmod3} B_e(r)
       =(1+o(1))\,e\log(X/e).
\]
For instance for \(e=X^\alpha,\ 0<\alpha<1/2\), the leading factor relative to \(e\log X\) is \(1-\alpha\); this was previously reached pointwise only in the large-trim range. The claim is a mean over prime wheel moduli, not an assertion about primes realizing a consecutive window.

## Exact duplicate subtraction

Put \(S=\{0\le s\le 2e:s\equiv e+j-1\bmod2\}\), \(a_s=3(s-e)+j\), \(M=|S|=e+O(1)\). The [disjoint divisor lists](https://github.com/eliottcassidy2000/math/commit/7d9a065871729e6a1bbc0d1252147370ab5c250d) give
\[
 B_e(r)=\sum_{s\in S}\tau((p-a_s)/6)-e\log e+O(e).
\]
Indeed the divisor ledger counts \(e/t+O(1)\) copies of each \(t\le2e\), since it counts \(s\equiv r\bmod 2t\) on an interval of length \(2e\). Only one actual veto is possible at each such \(t\). For \(t>2e\) the lists are disjoint. This is the source of the \(-e\log e\), not a prime-distribution correction.

## Mean on the full intermediate interval

Suppose \((\log X)^2\le e\le\sqrt X\). All shifts \(a_s\) are units modulo 6, lie in the same class modulo 6, and form a step-six interval. In particular \(|a_s|=O(\sqrt X)\), smaller than every prime under consideration. Set \(D=\sqrt X/(\log X)^C\) with \(C\) sufficiently large for [Bombieri’s large-sieve theorem](https://doi.org/10.1112/S0025579300005313). In the divisor hyperbola formula for \(\tau((p-a_s)/6)\), all divisors \(d\le D\) are automatically on the smaller side. Central squares cost \(O(\sqrt X)\) per shift by integer counting. Larger small-side divisors \(D<d\ll\sqrt X\) cost \(O(X\log\log X/\log X)\) per shift by [Montgomery–Vaughan Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) and the usual reciprocal-totient sum on that interval. Coprimality failures \((6d,a_s)>1\) contribute no primes, because they would force \(p\mid a_s\).

For each shift the small-divisor main term is \(2(\operatorname{Li}(2X)-\operatorname{Li}(X))\sum_{d\le D,(d,a_s)=1}1/\varphi(6d)\). The aggregate error of replacing progression counts by their main terms is \(O_A(MX/(\log X)^A)\) for the chosen log power: apply Bombieri–Vinogradov at both endpoints and use its maximum over coprime residues for each modulus, then sum the shift names. This is the standard [Titchmarsh hyperbola comparison](https://www.csun.edu/~sungjin/TitchmarshDivisorProblem.pdf) with the \(6d\) and the dyadic prime interval retained.

The difference from a per-shift proof is to sum the coprime shifts *now*. Möbius inversion on \(d\) with the 2- and 3-parts ignored gives
\[
 \#\{s:(d,a_s)=1\}=M\prod_{\ell\mid d,\,\ell>3}(1-1/\ell)+O(\tau(d)).
\]
This works across the negative shifts as well: \(a_s\) runs in one step-six interval not containing zero. Since \(\varphi(6d)=2d\prod_{\ell\mid d,\ell>3}(1-1/\ell)\), the **main factor cancels exactly for every modulus**:
\[
 \sum_{s}\sum_{\substack{d\le D\\(d,a_s)=1}}\frac1{\varphi(6d)}
 =\frac M2\sum_{d\le D}\frac1d+O(\log^2(2D)).
\]
For the error, \(\sum_{d\le D}\tau(d)/\varphi(6d)\ll\log^2(2D)\): expand the reciprocal prime product by squarefree divisors \(l\mid d\), use \(\tau(lm)\le\tau(l)\tau(m)\), and sum the convergent weights \(\tau(l)/(l\varphi(l))\) over squarefree \(l\).

Divide by the number of primes in the chosen lane, asymptotic to \((\operatorname{Li}(2X)-\operatorname{Li}(X))/2\). The full divisor-list mean is
\[
 M\log X+O(M\log\log X+\log^2 X).
\]
Subtract the duplicate contribution. The resulting error is \(o(e\log(X/e))\) throughout the intermediate interval; \(\log(X/e)\ge\frac12\log X\) there.

For \(e\le(\log X)^2\), use the existing uniform polylogarithmic law (subtract its cumulative unnormalized means at the two endpoints; \(\log(X/e)\sim\log X\)). For \(\sqrt X\le e=o(X)\), the pointwise large-trim law has error \(O(e+\sqrt X)\), negligible since \(\log(X/e)\to\infty\). This closes all sublinear scales.

The reordering is a named-modulus read: the [wide omitted crosses](https://github.com/eliottcassidy2000/math/commit/0b80b06763dbf1d264ac0badd81858f8aaece484) suggest retaining duplicate names until their common cut is priced, the [open-leg Smith transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) motivates averaging a shared modulus rather than unrelated local corrections, and the [four-prime carry veto](https://github.com/eliottcassidy2000/math/commit/d5c3fded141ae21ea30abd9598a80b81e684cea1) supplies the parallel distinction between integer counts and residue-side labels.

## Pointwise macroscopic trims: an exact paired-quotient staircase

There is also a closed pointwise count, useful when the trim is a fixed fraction of the selector size instead of sublinear. For \(e>0\) in the upper-wheel range \(2r<p\le3r+2\), with \(2e<r\), put
\[
 K=\max(0,\lceil r/(2e)\rceil-2).
\]
Then the remainder law gives the exact formula
\[
 B_e(r)=1+\left\lfloor\frac{r}{2(K+1)}\right\rfloor
 +\sum_{k=1}^K\left(\left\lfloor\frac r{2k}\right\rfloor-
                    \left\lceil\frac{r-2e}{2k}\right\rceil+1\right).
\]
To see this, pair quotients \(2k\) and \(2k+1\) in \(r=qt+s\). Their joint displacement interval is \(r/(2k+2)<t\le r/(2k)\), and both remainder conditions reduce to \(2kt\ge r-2e\). The intervals with \(k>K\) are saturated and join into a single initial interval; the strict lower boundary and the inclusive remainder bound give precisely the floor and ceiling above. Quotients 0 and 1 cannot pass; the standalone 1 counts zero. This was replayed against the unpaired remainder test on 7,957 integer pairs with \(r\le220,\ 1\le e<r/3\).

Writing \(\lambda=2e/r\), the closed profile is
\[
 B_e(r)=r\,\Phi(\lambda)+O(1+K),\qquad
 \Phi(\lambda)=\tfrac12\bigl(\lambda H_K+1/(K+1)\bigr).
\]
It is continuous and piecewise linear, becomes constant \(1/2\) when \(\lambda\ge1/2\), and has slope drops exactly when a quotient pair saturates. Equivalently \(r\Phi=e H_K+r/(2(K+1))\). For \(e/r\to0\) with \(e\gg\sqrt r\), this also gives the sharper pointwise expansion
\[
 B_e(r)=e\log(r/(2e))+(\gamma+1)e+O(e^2/r+r/e+1)
\]
by harmonic summation, with Euler's constant \(\gamma\). Thus the polynomial-trim mean and the fixed-fraction profile are distinct reads of one paired quotient ledger. The latter needs no averaging over primes at all once the prime-wheel remainder law applies.
