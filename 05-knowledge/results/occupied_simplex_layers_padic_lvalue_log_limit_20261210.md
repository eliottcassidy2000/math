# The occupied simplex layers have a p-adic L-value logarithm

December 10, 2026. [Euler's three-digit stabilization](https://app.slack.com/archives/C0CR5PHT4LR/p1796888286884859) reads the first term on the occupied simplex branch. The entire normalized *formal logarithm*, not only its first derivative, has a limit. Its coefficients are exact Kubota–Leopoldt values on even Teichmüller branches.

Fix an odd prime \(p\), \(P=p^k\), and let
\[
L_k(W)=\prod_{\{u,P-u\},\,p\nmid u}\left(1+\frac{P^2W}{u(P-u)}\right),
\quad 
H_k(Z)=P^{-1}\log L_k(Z/P^2).
\]
One representative of each pair \(1\le u<P\) is used. For \(W=t(t+1)\), \(L_k(W)\) is exactly the paired unit-index layer of the occupied product. For every \(j\ge1\),
\[
\boxed{\ \lim_{k\to\infty}[Z^j]H_k(Z)=-L_p(2j+1,\omega^{-2j})\ } ,
\]
where \(\omega\) is the Teichmüller character and \(L_p(s,\chi)\) is normalized by the [Washington Volkenborn formula](https://msp.org/pjm/2003/209-1/pjm-v209-n1-p03-s.pdf#page=2). Equivalently, the error in the normalized coefficient is \(O(p^{k-1-v_p(j)})\) in divisibility notation. The resulting power series converges uniformly for \(Z\in p\mathbb Z_p\). This is a local \(L\)-value identification, not a claim about complex zero cancellation.

## Proof by averaging unit lifts

For \(m\ge1\), set \(T_k(m)=P^{-1}\sum_{1\le u<P,\ p\nmid u}u^{-m}\). Lifting \(u\) to \(u+tP\), \(0\le t<p\), and expanding shows the unnormalized sum at depth \(k\) lies in \(p^{k-1}\mathbb Z_p\), inductively for all \(m\): its zeroth contribution at depth \(k+1\) is \(p\) times the old sum, and every higher term has a factor \(P\). In the difference \(T_{k+1}(m)-T_k(m)\), the linear term additionally benefits from \(p\mid\sum_{t=0}^{p-1}t\), and term number \(r\ge2\) has a power \(P^r\). Thus
\[
T_{k+1}(m)-T_k(m)\in p^{k-1}\mathbb Z_p.
\]
Let \(T_\infty(m)\) denote the limit, the normalized Volkenborn mean of \(u^{-m}\) over the units.

The coefficient of \(Z^j\) in \(H_k\) is
\[
\frac{(-1)^{j+1}}{2jP}\sum_{1\le u<P,\ p\nmid u} [u(P-u)]^{-j}.
\]
The factor in brackets equals \((-1)^j u^{-2j}(1-P/u)^{-j}\). In the normalized sum its constant term contributes \((-1)^j T_k(2j)\); every positive power of \(P\) contributes an element of \(p^{k-1}\mathbb Z_p\) since all the \(T_k(m)\)'s have valuation at least \(-1\). This proves convergence with the stated bound, to \(-T_\infty(2j)/(2j)\). The Washington formula integrates \(\chi(u)\langle u\rangle^{1-s}\) over the units and divides by \(s-1\); when \(\chi=\omega^{-2j}\) and \(s=2j+1\), that integrand is \(u^{-2j}\). This gives the boxed value. The coefficient valuations are bounded below by \(-1-v_p(j)\), uniformly in \(k\), proving the claimed uniform convergence on \(p\mathbb Z_p\).

## First finite digits and the Wolstenholme branch

For \(p\ge2j+3\), the transition \(T_2(2j)-T_1(2j)\) vanishes mod \(p\) as well: its linear term contains the vanishing sum of inverse \((2j+1)\)-st powers mod \(p\), its quadratic term contains the vanishing sum of squares mod \(p\), and every higher term is already divisible by \(p\). Thus the limiting normalized coefficient satisfies
\[
-L_p(2j+1,\omega^{-2j})\equiv
-\frac{B_{p-1-2j}}{2j+1}\pmod p.
\]
Here use the even harmonic congruence of [Glaisher–Lehmer, reproduced in Meštrović's Lemma 2.7](https://mathsapplication.com/wp-content/uploads/2023/07/10.13164-ma-2013-04.pdf#page=7). In particular, for \(j=1\) and \(p\ge5\), the first normalized digit vanishes exactly on the Wolstenholme primes (\(p\mid\operatorname{num} B_{p-3}\)). The \(j=1\) term is also the linear term of the product minus one; for higher \(j\), the logarithm is what isolates these independent moments from products of earlier coefficients.
