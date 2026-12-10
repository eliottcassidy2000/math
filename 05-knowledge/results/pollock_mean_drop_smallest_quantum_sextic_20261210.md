# Which Pollock mean drops admit the smallest nonzero quantum?

For \(F(x)=(x^3-x)/6\) and the target \(5F(M)+16M+9\), work in [Euler's paired-extreme chart with shifted indices summing to \(5M-h\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796916966350449). The smallest nonzero possibility for the difference of the squared **doubled** pair halfwidths is \(|d|=1\). The two halfwidths are then \(0,\tfrac12\). This note gives an exhaustive test for that quantum at every \(h>0\), refining [Kaczynski's first three dyadic depths](https://github.com/eliottcassidy2000/math/commit/f2017239e5e68a892fe4fa4ba6c40d2244ae1ba5).

Write \(h=2^s t\) with \(t\) odd. The test is:
- \(s\) must be **3, 5, or 6**. The odd quarter-coordinate numerator \(z\) may be any odd residue for \(s=3\), must be \(5,7\bmod8\) for \(s=5\), and \(1,3\bmod8\) for \(s=6\).
- At each odd prime power \(p^e\Vert t\) with \(p\ne3\), require a root modulo \(p^e\) of the **single**, \(h\)-independent sextic
  \[
   P(z)=(5z^3-64z-144)^2+5z^2-126
      =25z^6-640z^4-1440z^3+4101z^2+18432z+20610.
  \]
  The prime 3 imposes no condition. The odd exceptional primes 5, 7 and 139 allow every depth; 6053543 allows depth one only. All other odd primes allow every depth or none, according as \(P\) has a root modulo that prime.

The criteria are sufficient for an infinite branch of integral rescues, not just a finite-precision check. The number of admissible **mean drops** \(h\le X\) is
\[
                      \sim C X(\log X)^{-53/144},\qquad C>0.
\]
This only counts the smallest nonzero quantum in this chart. It neither rules out \(d=0\) nor asserts a sharp global balance constant for every \(h\); the \(|d|=1\) offsets repeat an index.

## Derivation

For \(h\) divisible by four, write
\[
 q_h(z)=5z^3-\tfrac{25h}{2}z^2+(10h^2-64)z-144-\tfrac83(h^3-h).
\]
For \(d=1\) put \(R=-q_h(z)\). The five offsets are two copies of \((-R-z)/4\), the two values \((R-z\pm2)/4\), and \(z-h\). All four extreme offsets are integral exactly when \(z\) is odd and \(R\equiv-z\bmod4\); then Euler's additional requirement \(hz\equiv0\bmod4\) forces \(4\mid h\). At such odd \(z\), \(q_h(z)\equiv z-h/2\bmod4\), so \(8\mid h\) is necessary and sufficient for the offsets. Reversing the pair widths gives the same tests with \(R=q_h(z)\). From the square sum (or direct substitution in the cubic identity), the remaining condition is
\[
   4h M=q_h(z)^2+5z^2-126-9hz+4h^2.
\]
Thus it remains to make the right side zero modulo \(4h\).

Put \(q_0(z)=5z^3-64z-144\). Modulo \(2^{s+2}\), the terms with \(h^2\) and \(8(h^3-h)/3\) inside \(q_h\) vanish, so \(q_h\equiv q_0-(25h/2)z^2\). On squaring, its cross term combined with \(-9hz\) is \(-2h\bmod 4\cdot 2^s\): indeed \(25q_0z^2+9z\equiv2\bmod4\). The extra square term vanishes if \(s\ge4\), and contributes \(2h\) if \(s=3\). Thus at \(s=3\) the test is \(P(z)=0\bmod32\); for \(s\ge4\) it is \(v_2(P(z))=s+1\). For odd \(z\), the values of \(P(z)\bmod256\) at \(z\equiv1,3,5,7\bmod8\) are \(128,128,64,192\). They are periodic mod 8: \(P'(z)\equiv0\bmod32\) from \(z^4\equiv1\bmod16\), and \(P''(z)/2=q_0'(z)^2+q_0(z)q_0''(z)+5\equiv0\bmod4\); higher Taylor terms after an increment of 8 are divisible by 256. This proves all dyadic depths, including the exclusion of every \(s\ge7\).

Modulo any \(p^e\Vert t\), \(p\ne3\), the right-hand side of the equation for \(4hM\) reduces to \(P\). For \(3^e\Vert t\), let \(b=8h/3\), and use the shifted condition \((q_0+b)^2+5z^2-126=0\bmod3^e\). If \(e=1\), \(q_0(z)\equiv z\bmod3\) as a function, and \(2bz+b^2=0\) is soluble since \(b\) is a unit. If \(e\ge2\), the reduction as a polynomial is \(z^4(z^2-1)\) with simple roots at \(1,-1\), so Hensel gives existence. CRT combines these odd conditions with the exact dyadic one. A passing residue class permits arbitrarily large negative \(z\); the cubic gives \(R>0\) there, and the resulting positive \(M\) grows as \(|z|^6\), much faster than any offset. It therefore gives genuine positive tetrahedral indices.

## Arithmetic census and exponent

The sextic discriminant is \(2^{24}3^6 5^8\cdot7\cdot139\cdot6053543\). For the exceptional odd primes other than 3, the simple roots 0 (at 5), 3 (at 7), and 21 (at 139) suffice. At 6053543, the only root mod the prime is \(1364382\), and it is double with \(P(1364382)/6053543\equiv4467999\) modulo the prime, so it cannot lift. At every other odd prime not dividing the discriminant there are only simple roots.

The factorization degree patterns modulo 19, 13, and 31 are respectively \(6\), \(1+5\), and \(1+2+3\). For clarity the monic factors are:
- 19: \(z^6+z^4+7z^3+9z^2+13z+15\);
- 13: \(z+3\) and \(z^5+10z^4+12z^3+7z+7\);
- 31: \(z+13,\ z^2+21z+29,\ z^3+28z^2+10z+26\).

By [Dedekind's Frobenius factorization theorem](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146), the Galois group is transitive, contains a 5-cycle, and contains a transposition (cube the \(1+2+3\) element). A 5-cycle excludes both possible block sizes 2 and 3; the conjugate-transposition graph of a primitive group is connected and its edges generate \(S_6\). Hence the group is \(S_6\). Its fixed-point fraction is \(1-265/720=91/144\). The odd part \(t\) has a multiplicative admissibility indicator, bounded by one, with that Frobenian prime mean. [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228#page=12) therefore gives the exponent \(91/144-1=-53/144\). Summing over \(s=3,5,6\) multiplies the odd-part constant by \(11/64\).

Exact checks: \(h=8,32,64\) have example means \(147024,75063443,3335993859\), using \(z=-1,-1,-5\); the resulting tetrahedral equalities were checked with integer arithmetic. An independent direct scan of the original divisibility test for all \(h\le512\) agreed with the criterion on all h, with 34 passing drops.

## Three distant archive checks

- [March, tournament rapidity reparameterization](https://github.com/eliottcassidy2000/math/commit/2be513d3d3b3aab90b85c76af0f7b88f3f681872): the real coordinate change is useful, but does not preserve a discrete grid by itself. Here use \(z=4k\) only together with its exact integrality test; no tournament/relativity claim transfers.
- [July, endpoint Galois carry torsor](https://github.com/eliottcassidy2000/math/commit/6c326b221374a70a5444e1d4af1d5d012d94219f): keep the exact Galois action separate from the number of phases. Here the \(5\)-cycle and transposition certify the action before weighting fixed-point primes.
- [October, sixth Collatz-clock sextic and sheet correction](https://github.com/eliottcassidy2000/math/commit/676c0c1fe12ed0d03c47c287bad159dc78ef5da3): check the actual polynomial on the actual residue sheet. At 3 the shift \(8h/3\) cannot be dropped even though the other terms divisible by \(h\) vanish; checking that sheet is what makes the odd condition independent of \(h\).
