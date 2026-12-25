# Exact periodic-exchange denominator and a shorter critical construction

Source: [Plasma's cycle chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/cycles.tex), periodic-exchange lemma. Use a base binary word \(W\) of length \(L\), weight \(H\), and numerator \(C=N(W)\). In copies \(W_j\), carry out the \(i\)th marked disjoint adjacent transposition \(01\leftrightarrow10\) just when \(t_i\mid j\), with pairwise coprime \(t_i\ge2\). Let \(R=\prod_i t_i\). Put
\[
 X=2^L,\quad Y=3^H,\quad F=X-Y,\quad
 G_i=(X^{t_i}-Y^{t_i})/F,\quad P=\prod_i G_i .
\]
Assume \(F>0\). The change \(c_i\) in \(N(W)\) from the \(i\)th edit is a signed monomial in 2 and 3, independent of the other edits because their intervals are disjoint and they preserve both length and weight.

**Exact denominator.** For the concatenated word of \(R\) copies,
\[
 q(w)=\frac{FP}{\gcd(F,J)},\qquad
 J=C\prod_i t_i+\sum_i c_i\prod_{j\ne i} t_j .
\]
In particular every independent period quotient \(G_i\) survives intact, and all remaining cancellation is read by the one base scalar \(J\).

The source's geometric sum gives the return point as \(A/(FP)\) with
\[
 A=CP+\sum_i c_iY^{t_i-1}P/G_i .
\]
If a prime divides different \(G_i,G_j\), it divides \(F\) by the standard identity \(\gcd(X^a-Y^a,X^b-Y^b)=X^{\gcd(a,b)}-Y^{\gcd(a,b)}\) for coprime \(X,Y\) (obtained by the Euclidean algorithm on the exponents). Modulo \(F\) one has \(G_i\equiv t_iY^{t_i-1}\). So the prime would divide \(t_i,t_j\), impossible. Hence only one summand in \(A\) can be nonzero modulo each prime dividing \(P\), and that summand is a unit: the transposition coefficient is prime to every \(G_i\), which itself is prime to six. Thus \(\gcd(A,P)=1\).

At a prime \(p\mid F\) with \(p\nmid P\), each \(t_i\) is a unit, and the geometric-sum congruence gives \(A/P\equiv C+\sum c_i/t_i\bmod p^{v_p(F)}\). At \(p\mid F\cap P\) exactly one \(t_i\) is divisible by \(p\), and \(J\) is a unit by its \(i\)th summand; \(A\) is already known to be a unit there. Consequently \(\gcd(A,F)=\gcd(F,J)\), as required.

Example \(W=0010001\), swap at zero-based positions 1 and 5, periods 2 and 3: \(F=119,\ C=76,\ c_1=-6,\ c_2=-32,\ J=374\), so \(\gcd(F,J)=17\) and \(q=16,894,703\). An integer replay of the full word's numerator checked the formula on 980 inputs: \(4\le L\le8\), coprime \(L,H\), positive \(F\), every two original 01 sites, and period pairs \((2,3),(2,5),(3,4),(3,5),(4,5)\).

**More economical primitive examples if the final word need not stay in the two-parent language.** Use the source's two same-side Farey neighbors \(a,b\), with lengths \(\ell,\ell-d\) and deficits \(0<x<1/\ell\), \(1/\ell<y<2/\ell\). Take the single Christoffel word of their mediant as \(W\). It has coprime counts, \(L\asymp\ell\), and deficit \(\delta_0=x+y\in(1/\ell,3/\ell)\). Its slope exceeds \(1/2\) for large \(\ell\), so the lower word has no 00 and possesses \(L-H\asymp L\) disjoint 01 sites. This is enough to place the whole exchange menu inside one base, without paying \(m\) copies of its length.

Let \(P_m\) be the product of the first \(m-1\) odd primes and take \(m\) largest with \(2P_m\le \ell/4\). Choose the \(m\) periods as those odd primes and the largest power \(2^e\) with \(2^eP_m\le\ell/4\). Then \(\ell/8<R\le\ell/4\), \(m=O(\log\ell/\log\log\ell)\), and \(\sum_i t_i=O(m^2\log m)\) by the prime number theorem and maximality of \(m\), which gives \(2^e<2p_m\) for \(p_m\) the next odd prime. Set \(n=LR,\ k=HR\). The deficit \(n\log_3 2-k=R\delta_0\in(1/8,3/4)\) puts the word at the critical weight and gives \(D(w)\asymp2^n\). The word is primitive: its least period must be a multiple of \(L\) by coprime counts of \(W\), and each marked site forces its block-index period to be divisible by the corresponding \(t_i\). Therefore \(n\asymp\ell^2\), and
\[
 \log_2 q(w)\le L\sum_i t_i
     =O\!\left(\sqrt n\,\frac{(\log n)^2}{\log\log n}\right).
\]
This improves the stated construction scale only for **unrestricted primitive critical words**. The edits inside \(W\) need not be exchanges of the original two Christoffel blocks, so it is not an improved upper within Plasma's more restrictive two-parent family. It does not produce integer positive cycles or coprime total counts.
