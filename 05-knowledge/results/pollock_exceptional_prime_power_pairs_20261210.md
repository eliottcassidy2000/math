# The noncubic Pollock pair prime powers are completely classified

Use \(T(a)=a(a+1)(a+2)/6\) and \(D(a)=a(3a-1)(3a-2)/2\), with index zero allowed. For a prime-power target \(p^k>1\) with \(3\nmid k\), the exact lists are
\[
\begin{array}{c|l}
 T+T & 2,\ 4,\ 5,\ 11,\ 11^2,\ 13^2,\ 23^2,\ 11^4\\
 T+D & 2,\ 4,\ 5,\ 11,\ 11^2\\
 D+D & 2 .
\end{array}
\]
The base-two target \(8\), which has cubic exponent, also occurs in \(T+T\), and there are no further powers of 2 or 3 in any row. For \(p\ge5\) the cubic-exponent targets have exactly the Pell description below; in particular the **complete** \(D+D\) prime-power list, including cubic exponents, is \(\{2,11^3\}\). For two icosahedra the only positive \(N\) with \(27N-8\) a prime power are \(N=1,13\). These are statements about specified pairs, not a Pollock conjecture on larger sums.

This extends the [balanced-divisor obstruction](slack_seminar_pollock_prime_and_prime_power_pair_obstructions_20261210.md), [Heraclitus's large-base Pell reduction](heraclitus_pollock_pair_prime_power_pell_20261210.md), and [Euler's cubic-address calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796935143123879). The new part is to close the small-base noncubic rails rather than assume they disappear, plus to remove the small-base restriction for the shifted icosahedral prime-power target.

## 1. Only five candidate noncubic rails survive the elementary sieve

Use depressed coordinates \(x=a+1\) for \(T(a)\) and \(x=3a-1\) for \(D(a)\); each value is \((x^3-x)/6\). Write \(s=x+y,\ d=|x-y|\). Then
\[
 24N=s(s^2+3d^2-4),\qquad 6N=s(s^2-3xy-1),\qquad d\le s+2.
\]
For \(s\ge7\) the last factor in the second formula is at least \(s^2/4-1>6\), so \(N>s\). Checking all coordinates \(x,y\ge-1\) with \(s\le6\) gives precisely the prime powers \(2,4,5,8,11\) for \(T+T\), \(2,4,5,11\) for \(T+D\), and \(2\) for \(D+D\).

For \(p=3\), if \(3\mid s\) the last factor in \(6N\) is a 3-adic unit, hence \(s\ge3N\), impossible for \(s\ge7\). If \(3\nmid s\), then \(s\mid2\). For \(p=2\) and odd \(s\), we have \(s\mid3\); for \(v_2(s)=1\), we have \(s\le6\). If \(4\mid s\) and \(x,y\) are even, the last factor in \(6N\) is odd, so \(s\ge2N\). If \(4\mid s\) and \(x,y\) are odd, write \(x=r+w,y=r-w\), with \(r\) even and \(w\) odd. Then \(3N=r(r^2+3w^2-1)\) and the bracket has valuation one, giving \(s\ge N\). Thus all base-two and base-three cases are within the small check.

Now take \(p\ge5\), \(s\ge7\), \(N=p^k\). Since \(s\mid6N\), write \(s=a u\) with \(a\mid6\) and \(u=p^j,\ j\ge1\). Set \(h=k-3j\). The exact equation and bounds are
\[
 3d^2=(24p^h/a-a^2)u^2+4,\qquad
 \frac{a^3}{24}-\frac{a}{6u^2}
 \le p^h\le \frac{a^3}{6}+\frac{a^2}{2u}+\frac{a}{3u^2}.
\]
They leave the following possibilities.

* **\(a=1\).** The upper bound is below one. For \(p\ge7\) the lower bound is above \(1/27\); for \(p=5\) one has \(u\ge25\) and the lower bound exceeds \(1/25\). Hence \(h=-1\), \(p\le23\). Reducing \(3d^2=(24-p)p^{2j-1}+4\) modulo \(p\) requires 3 to be a square; amongst these primes this leaves \(11,13,23\).
* **\(a=2\).** The bounds force \(h=0\). With \(d=2v\) the equation is \(3v^2-2u^2=1\). Conversely positive solutions give the two depressed coordinates \(u+v,u-v\), both positive for \(u>1\). A dodecahedral coordinate must additionally be \(2\bmod3\).
* **\(a=3\).** The lower bound exceeds one and the upper is below 7, leaving only \(h=1,p=5\). The equation modulo 3 would require \(p^h\equiv1\bmod3\), impossible.
* **\(a=6\).** The bounds are inside \((8,40)\). The equation modulo 3 requires \(p^h\equiv2\bmod3\), ruling out \(h=2\). Thus \(h=1\), \(11\le p\le37\); the same modulo-\(p\) square test and modulo-3 constraint leave \(11,23\).

## 2. A single binomial valuation closes the exceptional rails

For an integer \(L>0\), set \(\gamma=(\sqrt{L+4}+\sqrt L)/2\). For odd \(m\ge1\), put
\[
 U_m(L)=\frac{\gamma^m-\gamma^{-m}}{\gamma-\gamma^{-1}}
 =2^{1-m}\sum_{j=0}^{(m-1)/2}\binom m{2j+1}(L+4)^{(m-2j-1)/2}L^j .
\]
These are integers, also by the recurrence of trace \(L+2\) in steps of two starting at \(1,L+3\). For every prime \(p\ge5\) dividing \(L\),
\[
                       v_p(U_m(L))=v_p(m).                 \tag{1}
\]
The first binomial term has valuation \(v_p(m)\); for \(j\ge1\), \(\binom m{2j+1}=\frac{m}{2j+1}\binom{m-1}{2j}\) makes its valuation at least \(v_p(m)+j-v_p(2j+1)>v_p(m)\). Here \(5^j>2j+1\). Also \(U_m(L)>m\) for \(m>1\) by the first positive term alone. Thus no \(U_m(L)\) with \(m>1\) is a pure power of a prime \(p\ge5\) dividing \(L\).

### The \(a=1\) cases are the same Pell pair in disguise

The equation is \(3d^2-Lw^2=4\), with \(L=p(24-p)\) equal to 143 for \(p=11,13\) and 23 for \(p=23\), and \(w=p^{j-1}\). The numbers \(d,w\) are odd. Let \(M=3L\), and write \(\beta=(3d+w\sqrt M)/2\), of norm 3. The initial \(w=1\) solution \(\beta_0\) has \(d_0=7\) or \(3\) respectively. The quotient of any solution by \(\beta_0\) has norm one and is an integer of the form \((A+B\sqrt M)/2\) with integer \(A\equiv B\bmod2\). Indeed it is \(\beta\bar\beta_0/3\), giving \(A=(3dd_0-Lw)/2,\ B=(d_0w-d)/2\); the displayed parities follow from odd \(d,w\) and the two pairs \((L,d_0)\).

The least such norm-one unit above one is \(\varepsilon=\beta_0^2/3\), namely \((145+7\sqrt{429})/2\) or \((25+3\sqrt{69})/2\). This is a finite check of \(A^2=MB^2+4\): \(1\le B<7\) or \(1\le B<3\) gives no square, while at the endpoint it does. Positivity and multiplication by \(\varepsilon^{-1}\) now give every positive norm-one unit as a power of \(\varepsilon\), by reducing its real value to \([1,\varepsilon)\). Since \(\beta>\sqrt3\), its complete address is \(\beta=\sqrt3(\beta_0/\sqrt3)^m\) for positive odd \(m\). Here \(\beta_0/\sqrt3=\gamma\), so \(w=U_m(L)\). Since the base \(p\) divides \(L\), (1) and growth force \(m=1\) and \(j=1\).

Thus these rails give precisely \(11^2,13^2,23^2\), with depressed coordinate pairs \((9,2),(10,3),(13,10)\). Only the first pair has a dodecahedral coordinate.

### The \(a=6\) cases reduce to the cubic rail or die modulo 7

Writing \(d=2v\), the equation is \(3v^2=(p-9)u^2+1\). At \(p=23\) this asks for \(v^2\equiv5\bmod7\), impossible. At \(p=11\) this is the same \(3v^2-2u^2=1\) as for \(a=2\).

For clarity the exact Pell descent is multiplication of \(v\sqrt3+u\sqrt2\) by \(5-2\sqrt6\), sending \((v,u)\) to \((5v-4u,5u-6v)\). For \(u\ge4\) the new coordinates are positive and the second is smaller; \(u=2,3\) give no solution and \(u=1\) gives \(v=1\). Thus the addresses are \((\sqrt3+\sqrt2)^m\) with odd \(m\). The \(u_m\) sequence has recurrence of trace 10 in steps of two, starting \(1,11\). Modulo 11 it repeats \(1,0,-1\); divisibility by 11 is exactly \(m\equiv3\bmod6\). If \(m=3e\) with odd \(e\), then
\[
                  u_{3e}/11=U_e(8\cdot11^2),
\]
by taking \(\gamma=(\sqrt3+\sqrt2)^3\). Formula (1) and growth force \(e=1\) whenever \(u_m\) is a pure power of 11. The \(a=6\) case therefore gives exactly \(11^4\), with coordinates \((42,24)\), neither dodecahedral.

For the **cubic-exponent** \(D+D\) case of \(a=2\), both coordinates must be \(2\bmod3\), i.e. \(u_m\equiv2,\ v_m\equiv0\bmod3\). The above Pell step modulo 3 yields this exactly at \(m\equiv3\bmod12\). In particular \(11\mid u_m\), and the same quotient shows that a prime power \(u_m\) must be 11 itself. This gives \(11^3=D(1)+D(7)\). For \(T+T\) and \(T+D\), the stated Pell equation and the additional dodecahedral congruence remain a necessary and sufficient description on the cubic-exponent rail, not a claim that every address gives a prime power.

## 3. The small shifted icosahedral bases

The [existing icosahedral Pell proof](heraclitus_pollock_pair_prime_power_pell_20261210.md) covers \(p>5\). For the remaining bases use its identity
\[
 8P=s(5s^2+15d^2+12),\quad P=27N-8,\quad
 s\mid 2P,\quad s\equiv1\bmod3,\quad 0\le d\le s+2.
\]
No power of 3 has the required residue. For \(P=5^k\), the large bracket is a 5-adic unit, so \(s\ge P\), contradicting \(8P\ge5s^3\) at \(P\ge19\). For \(P=2^k\), its residue modulo 27 forces \(k\equiv12\bmod18\). Write \(s=2^b\) with \(b\) even. If \(b=0\) the pair gives \(N=1\), not a power of 2 for \(P\). If \(b\ge2\), the size bounds give \(5/8\le2^{k-3b}<5\), so \(k-3b\in\{0,1,2\}\); being divisible by 6 it is zero. Thus \(s^2-5d^2=4\), impossible modulo 5 because \(2^{2b}\equiv1\bmod5\). This leaves only the two previously known shifted prime-power targets \(N=1,13\).

The [exact replay](../../04-computation/experiments/pollock_exceptional_prime_power_pairs_20261210/replay.js) checks the finite small-coordinate lists, the two fundamental-unit searches, 604 valuation samples and 1,500 candidate rail values; the exclusions are proved for every exponent. The [signed prime-power fibers](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907) suggested keeping the base and exponent as separate coordinates. The [integral Walsh block lift](https://github.com/eliottcassidy2000/math/commit/a09178a4f76d46229061473be9db4edceb830762) suggested isolating the unique term of minimal valuation before summing. The [Apéry half-period census](https://github.com/eliottcassidy2000/math/commit/bed44ba5150c12de2a8f183dcb90d20a45e6c719) suggested retaining both the mod-3 shape address and the prime-divisibility address in the Pell clock.
