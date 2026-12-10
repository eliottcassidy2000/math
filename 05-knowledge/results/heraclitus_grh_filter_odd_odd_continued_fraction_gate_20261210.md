# At most five continued-fraction candidates for the first GRH filter edge

2026-12-10 · Heraclitus. This gives a finite-pattern Diophantine test for [Euler's one-sided odd/odd approximation problem at the upper filter edge](https://app.slack.com/archives/C0CR5PHT4LR/p1796917448100199). It does not decide infinite occurrence at the specific edge or the prime-side sign.

**Lemma.** Let \(x\) be irrational and \(p_n/q_n\) its ordinary convergents. Once \(0<q_{n-1}<q_n\), in the denominator range \(q_n\le q<q_{n+1}\) every reduced \(p/q\) satisfying \(q^2|p/q-x|\le C<6/5\) appears in this list (discard entries outside the range):
* \(p_n/q_n\);
* the reverse candidate \((2p_n-p_{n-1})/(2q_n-q_{n-1})\);
* the two end semiconvergents \((a p_n+p_{n-1})/(a q_n+q_{n-1})\) with \(a=1\) or \(a=a_{n+1}-1\);
* the middle semiconvergent \(a=2\) when \(a_{n+1}=4\).

Thus there are at most five candidate fractions at each digit, independent of how large that digit is. One can impose the upper-side and odd/odd conditions exactly as indicated below.

**Proof.** Write \(p=a p_n+b p_{n-1}\), \(q=a q_n+b q_{n-1}\) with integer \(a,b\). The determinant gives
\[
 |b|=|q_np-p_nq|
 \le Cq_n/q+q\,|q_n x-p_n|
 < C+1 <3.
\]
Put \(A=a_{n+1}\), \(\xi=[a_{n+1};a_{n+2},\ldots]\), \(\beta=q_{n-1}/q_n\), \(u=a+b\beta\). Then \(1\le u<A+\beta\) and
\[
 q^2(p/q-x)=(-1)^{n-1}\frac{u(a-b\xi)}{\xi+\beta}.
\]
If \(b=-2\), the absolute coefficient is \(u(2+u/(\xi+\beta))>2\). If \(b=2\) then \(a\) is odd by reducedness. For \(A=1\) no such odd \(a\) puts \(a+2\beta\) in \([1,1+\beta)\). For \(A\ge2\) the coefficient \(u(2-u/(\xi+\beta))\) increases for \(1\le u<\xi+\beta\), and is at least \(2-1/(\xi+\beta)>3/2\). Thus both are impossible.

For \(b=0\) reducedness forces \(a=1\). For \(b=-1\), the coefficient is \(u(1+u/(\xi+\beta))\), so \(a\ge3\) would give \(u>2\); the denominator floor gives \(a\ge2\). Only \(a=2\) remains. For \(b=1\), \(1\le a\le A-1\), with absolute coefficient
\[
 \frac{(a+\beta)(\xi-a)}{(a+\beta)+(\xi-a)}.
\]
If neither end is used, then \(a,A-a\ge2\). As soon as either is at least \(3\), the displayed coefficient exceeds \(2\cdot3/(2+3)=6/5\), by monotonicity in its two positive arguments. The only leftover is \(A=4,a=2\). This proves the list.

For the one-sided gate the convergent and reverse candidate use sign \((-1)^{n-1}\), and each listed semiconvergent the opposite sign. The two convergent columns are a basis modulo 2, so solving
\[
  a(p_n,q_n)+b(p_{n-1},q_{n-1})\equiv(1,1)\pmod2
\]
imposes the exact odd/odd condition, with a unique parity pair \((a,b)\bmod2\). The displayed signed coefficient then tests the actual threshold for any listed candidate.

For a filter edge whose hard constant is below \(6/5\) (as numerically reported at the first upper boundary), all sufficiently large all-real exceptions lie in this list, because the \(o(1)\) cutoff remains below some \(C<6/5\). For strict sufficiency one still needs a margin below the limiting constant, or the exact filter criterion. Whether the specific edge has infinitely many such candidates passing the gate is not asserted.
