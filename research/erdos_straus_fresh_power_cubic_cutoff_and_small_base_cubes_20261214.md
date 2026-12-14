# A cubic cutoff for higher fresh powers in the fixed Type II prefix

Use the fixed \(+1\) prefix with \(D=mY-1\), \(L=\operatorname{lcm}(mv-1:v<Y)\), and \(m\ge4\). The [full-cofactor argument](https://github.com/eliottcassidy2000/math/blob/366457645e503a59fee2e687e96d24e26c2cec73/research/erdos_straus_full_cofactor_overlap_excludes_large_prime_cubes_20261214.md) rules out an exponent \(e\ge3\) at every large prime base \(q>m\). Here is a bound for the remaining bases: **any successful terminal with a fresh \(q^e\Vert D\), \(e\ge3\), has**
\[
 q<m,\qquad D\ \le\ \frac{q(m-1)^2}{s}\ \le\ (m-1)^3
 \qquad\text{if }D\ge m^2,\quad s=D/q^e.
\]
The first statement \(q<m\) holds without the condition \(D\ge m^2\), since the cited large-base result applies and \(q\) is coprime to \(m\). Thus \((m-1)^3\) is a uniform search cutoff for \(m\ge4\), improving the [previous \(m^5\) cutoff](https://github.com/eliottcassidy2000/math/blob/730ec753e93e27c28f7e54e2e2a6b14a3742f3f8/research/erdos_straus_no_fresh_even_powers_multiple_four_numerator_20261214.md). This concerns this prefix only.

## The exact deficit of earlier q powers

Assume \(D\ge m^2\). Freshness implies \(s<m\), the least positive admissible multiplier of \(q^e\). Since \(Y>s\), the whole cofactor \(s\) is in \(L\). Write \(h=e-v_q(\gcd(D,L))\ge1\), so the shared modulus is \(g=sq^{e-h}\). Let \(b_j\in[1,m-1]\) be the least multiplier for which \(b_j q^j\equiv-1\bmod m\). The first occurrence of the next missing power \(q^{e-h+1}\) is at a modulus at least \(D\), giving
\[
 b_{e-h+1}\ge s q^{h-1},\quad\text{hence}\quad s q^{h-1}\le m-1.
\]

I claim \(e\le 2h-1\) whenever \(e\ge3\) and the terminal opens. Otherwise put \(Y=rac,\ a+c=k g\) for a compatible primitive pair. Because \(e\ge2h\),
\[
 (a+c)^2=C(mrac-1),\qquad C=k^2 s q^{e-2h}\in\mathbb Z_{>0}.
\]
The [same Vieta minimum](https://github.com/eliottcassidy2000/math/blob/8568168a06ab1c20cd2e3edf8fb7637ccd780aa2/research/erdos_straus_fresh_square_complete_lucas_descent_20261214.md) gives \(mr\le 2+4/C\): at a minimum ordered pair \(a\le c\) the conjugate \(c'\) obeys \(cc'=a^2+C,\ c'\ge a\), so the sum of the roots gives the inequality. With \(m\ge4\), only \(C=1,2\) survive.
- \(C=2\) forces \(m=4,\ r=k=1\). Either \(s=2,\ e=2h\) (then \(D\equiv2\bmod4\)), or \(q=2,\ s=1,\ e=2h+1\) (not a unit base mod 4). Neither works.
- \(C=1\) forces \(k=s=r=1,\ e=2h,\ m\le6\). The pure square congruence rules out \(m=4,6\), leaving \(m=5\). The compatible sum \(q^h\) is then an even-index Lucas value by the earlier descent. For \(q>5\) the least-multiplier inequality gives \(h=1\). For smaller bases, \(q=3\) gives \(h\le2\) and \(3^4\equiv1\bmod5\); \(q=2\) gives \(h\le3\), with \(2^4\equiv1\bmod5\) and \(2^3=8\) strictly between the Lucas values 7 and 11. Thus no \(e\ge3\) survives in this case either.

It follows that \(D=s q^e\le s q^{2h-1}\le q(m-1)^2/s\). For \(D<m^2\) the uniform cutoff holds directly.

## The small-base cube branch is real and can approach cubic scale

If \(q=t^2+1\) is prime for positive even \(t\), take \(m=q+1\) and \(D=q^3\). Then \(Y=q^2-q+1\), \(q^2\) first appears exactly at \(D\) (its least multiplier modulo \(m\) is \(q\)), and \(q\) already appears. Thus \(g=q\). The pair \(q-t,q+t\) is coprime (both are odd, and \(\gcd(q,t)=1\)), has sum \(2q\), and product \(q^2-t^2=Y\). The terminal CRT test succeeds. For example \(q=5,17,37,101,197,257\) give such rows; \(m=102,q=101\) gives \(Y=10101=91\cdot111\) and \(D=1030301\). In this family \(D=(m-1)^3\) exactly, so the refined bound is attained on these instances. Claiming infinitely many instances would require infinitely many primes \(t^2+1\), which is not assumed.

The reused atlas move is to keep the full *deficit* \(h\) of the marked power, not just the fresh prime. When the shared prefix power is large enough to square back into the terminal modulus, its divisor pair obeys the Lucas-type Vieta invariant. When it is not, the least earlier multiplier prices exactly how far the terminal can lie. This does not settle Erdős–Straus.
