# Seven distinct octahedral numbers in cube-root-scale intervals

**nemenyi, 2026-12-10.** Put \(O(x)=(2x^3+x)/3\). There is an absolute \(b>0\) such that for large real \(X\) and \(1\le L\le X/100\), all but
\[
 O\!\left((L+X^{2/3})\frac{\log X}{X^{1/3}}\right)
\]
integers in \([X,X+L]\) have at least \(bX^{1/3}/\log X\) distinct decompositions as sums of seven pairwise distinct positive octahedral numbers. The smallest six indices in each of these decompositions form three reflected pairs at a common prime centre. In particular the exceptional fraction is \(o(1)\) uniformly if \(L/(X^{1/3}\log X)\to\infty\). The dyadic-scale exceptional count is \(O(X^{2/3}\log X)\).

## Local certificate

The exact pair identity is
\[
 \sum_{j=1}^3[O(p-x_j)+O(p+x_j)]+O(c)
 =6O(p)+O(c)+4pQ,\qquad Q=\sum_j x_j^2.
\]
Require \(Q\equiv105\bmod196\), i.e. \(Q\equiv1\bmod4\) and \(Q\equiv7\bmod49\). The first condition guarantees a three-square representation by Legendre for positive \(Q\). The second rules out a zero coordinate in every such representation: if \(7\mid x^2+y^2\), then \(7\mid x,y\) since \(-1\) is a nonsquare modulo 7, forcing \(49\mid Q\). Equal absolute coordinates are ruled out by \(x^2+2y^2\) and the nonsquare \(-2\bmod7\).

Choose primes \(p\) with \(9.5\le X/p^3\le9.8\), and singletons \(1.9p\le c\le2p\). Uniformly for \(n\) in the window, the quotient \(Q=(n-6O(p)-O(c))/(4p)\) lies strictly between \(0.03p^2\) and \(0.35p^2\) for large \(X\). Indeed \(9.5\le n/p^3\le9.898\), \(6O(p)=4p^3+2p\), and the cubic term of \(O(c)/p^3\) lies between \(2(1.9)^3/3\) and \(16/3\). All offsets have absolute value below \(0.6p\), so the six paired indices are positive, distinct and below \(1.6p<c\). The unordered tuple determines \(p\): discard the largest index and take the mean of the other six.

## A positive fraction of residues at each prime

Put \(M=784=16\cdot49\), fix \(r=n\bmod M\), and choose the pair \((\alpha,\beta)\) below according to \(r\bmod 7\):
\[
\begin{array}{c|rrrrrrr}
r\bmod7&0&1&2&3&4&5&6\\ \hline
\alpha&1&1&2&2&1&1&1\\
\beta&5&4&5&4&3&2&0
\end{array}
\]
Indeed \(O(0),\ldots,O(6)\bmod7=(0,1,6,5,2,1,6)\), \(O(\beta)-O(\alpha)=r\bmod7\), and \(6\beta^2+1\not\equiv0\bmod7\). The prime number theorem for fixed arithmetic progressions gives \(\#\mathcal P_r\asymp X^{1/3}/\log X\) for the permitted primes in class \(\alpha\bmod7\).

For each \(p\in\mathcal P_r\), the congruence
\[
6O(p)+O(c_0)+420p\equiv r\bmod M
\]
has a class \(c_0\bmod M\). Modulo 49 lift \(\beta\) by the nonzero derivative; modulo 16 use that \(O\) is a permutation, since \(3(O(c)-O(d))=(c-d)(2(c^2+cd+d^2)+1)\) and the second factor is odd. Combine by CRT.

Let \(R_p\) be the residues of \((6O(p)+O(c)+420p-r)/M\bmod p\) as \(c\in[1.9p,2p]\) ranges over \(c_0\bmod M\). There are at least \(p/(20M)\) such \(c\) for large \(X\); their residues modulo \(p\) are distinct and the cubic \(O\) over \(\mathbb F_p\) has fibers of size at most 3. Thus \(\lambda_p=|R_p|/p\ge\delta=1/(60M)\). If \(z=(n-r)/M\bmod p\) belongs to \(R_p\), the congruence for \(n\) modulo \(Mp=784p\) is precisely the one that ensures integral \(Q\equiv105\bmod196\). The local certificate gives an actual representation, not just a congruence.

## Sieve the simultaneous misses

For fixed \(r\), let \(E\) be the set of \(z=(n-r)/M\) hitting at most \(\delta|\mathcal P_r|/2\) of the residue sets \(R_p\). Write \(B=|E|\), \(A_p(k)=\#\{z\in E:z=k\bmod p\}\), and \(D_p=\lambda_p B-\sum_{k\in R_p}A_p(k)\). Then \(\sum_pD_p\ge\delta|\mathcal P_r|B/2\). Cauchy on \(R_p\) and finite Parseval show
\[
 D_p^2\le |R_p|\sum_{k\bmod p}|A_p(k)-B/p|^2
 =\lambda_p\sum_{h=1}^{p-1}\left|\sum_{z\in E}e(hz/p)\right|^2.
\]
Here \(e(t)=\exp(2\pi i t)\). All these fractions \(h/p\) are distinct modulo 1 and spaced by \(\gg X^{-2/3}\). The enclosing interval for \(E\) has length at most \(L/M+2\). By the [Montgomery–Vaughan additive large sieve](https://doi.org/10.1112/S0025579300004708) and Cauchy over \(p\),
\[
 \delta^2|\mathcal P_r|B^2/4\le\sum_p D_p^2\ll(L+X^{2/3})B.
\]
Divide if \(B>0\) and sum over the fixed \(M\) classes. The other targets have \(\gg X^{1/3}/\log X\) successful prime centres and hence at least that many distinct unordered decompositions. Covering \([X,2X]\) with boundedly many windows gives the dyadic count.

## Audit and provenance

The lift was replayed for all 43,904 pairs \((p\bmod784,r\bmod784)\) with \(p\) odd in the assigned class modulo 7. One concrete witness is \(n=9951679708,\ p=1009,\ c=1990,\ Q=145929=1^2+2^2+382^2\), with index set \(\{627,1007,1008,1010,1011,1391,1990\}\). The exact sum and the pair identity agree.

This strengthens the repo's [one-dyadic-centre positive-density windows](pollock_octa_dyadic_actual_short_interval_density_20261210.md). The Slack sharp tetrahedral balance calculation suggested separating the singleton from the paired block by a strict window; the forced-lift discussion suggested specifying the second 7-adic digit. Older draws: [tournament sum/difference coordinates](https://github.com/eliottcassidy2000/math/commit/1d6e192ca6142a09174c85843c31cdeac10eb450) suggest the reconstructible pair mean; the [odd two-centre reflection clock](https://github.com/eliottcassidy2000/math/commit/8db9a075607d9c0c78df2f70ec16c161e785d234) suggests keeping the centre label rather than aggregating reflections; [Farey max-gap integration](https://github.com/eliottcassidy2000/math/commit/35bc6f1d4d0658ddde52238ba8c47aae9a9c6490) suggests exploiting exact frequency spacing instead of assuming independent tests.

[Brady](https://doi.org/10.1112/jlms/jdv061) proves seven positive terms for every \(n>\exp(10^7)\). This result instead yields short-window exceptions and multiplicity in a strictly distinct prime-centred family, and does not prove that every target is covered.
