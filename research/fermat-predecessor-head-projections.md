# A two-sided exclusion at the Fermat predecessor and two longer windows

**PROVED using exact finite sieves.** Write
\[
 n\ge33,\quad k=2^n,\quad m=k/2,\quad X=2^m,\quad
 P=X^2+1,\quad L=(P-1)/(4k),\quad J=1+X .
\]
Let \(y^2=2^a J\bmod P\) for an **odd** exponent \(a\).
For the actual \(y=3^{L/2}\), this is necessary at a prime by the
[two-term orientation](fermat-double-sign.md). Indeed
\(a=3k/4+(A-1)/2\bmod 2k\) there, and
\(A=-(3^{k/2}-1)/(2k)\equiv3\bmod4\) by the
[orientation recurrence](fermat-early-pepin.md).

As in the [dyadic collision bound](fermat-dyadic-collision-bound.md),
a hit is a constant run of length \(m-8\) in the binary expansion
of \(3^t y/P\) modulo one. Negative times use the inverse of 3
modulo \(P\). A hit has a head, a position \(i\) at which
\[
                   r=|2^i3^t y|_P\le256X
                   \quad\text{is odd},
\]
where the bars denote distance to zero modulo \(P\). Indeed
\(P/2^{m-8}=256X+256/X\), and an even small lift can be halved
by going back one position. Use the square label at that head
\[
 (2^iy)^2=s2^j(X+\delta)\bmod P,\qquad
     s,\delta\in\{-1,1\},\quad 0\le j<m.
\]
Since \(X^2=-1\bmod P\), multiplying \(J\) successively by \(X\)
gives the four signed shapes. Thus \(j=a+2i\bmod m\) is **odd**.

The following are forbidden.

* **Every hit** at every time \(-3\le t\le8\).
* **High positions.** Any head with \(m-j\le6\) at any
  \(t\ge0\) satisfying \(9^t<X\).
* **The minus shape.** Any head with \(\delta=-1\) at any
  \(t\ge0\) satisfying \(2^j9^t\le2^{21}X\).

No second hit is needed. In the interval \(0\le t\le k/16\) a surviving head must
also have \(m-j\ge7\) and either \(\delta=1\) or
\(j>m+21-t\log_2 9\). These tests use the original length
\(m-8\), including in the windows beyond time zero where the
[other tripling sieve](fermat-predecessor-tripling-windows.md)
uses length \(m-4\). The conditions on \(j\) apply to the head,
which can differ from an arbitrary starting position of the run.

**OPEN.** A hit in any forbidden range for the actual predecessor
would disprove the predicted landing. No existence of such hits
for every \(n\ge33\) follows. The exclusions are arithmetic
restrictions on individual hits.

## 1. Short times on both sides

There is no time-zero hit by the
[predecessor run bound](fermat-predecessor-run-gap.md).
At \(t=-h\), \(1\le h\le3\), a head gives
\[
        9^h r^2=qP+s2^j(X+\delta).                             \tag{1}
\]
The signed term has absolute value below \(P\). Thus
\(0\le q\le729\cdot65536\), and \(q\) is odd. The right
side must vanish modulo 9, and its residue modulo 8 must be
one. Hence
\[
  q\equiv-s2^j(X+\delta)P^{-1}\bmod9,\qquad
  q\equiv1\bmod8\quad(j\ge3).
\]
At \(j=1\) the residue modulo 8 can be 3 or 7 instead.
Combining these gives a progression of step 72 for each choice.

For positive times take the **first** head at this fixed position.
If \(3\mid r\), the preceding time has a head \(r/3\) at the
same position by invertibility of 3, which is impossible.
Here the equation is
\[
        r^2=qP+s2^j9^t(X+\delta).                              \tag{2}
\]
Consequently \(q=2\bmod3\), since \(P=2\bmod3\).
The same restrictions modulo 8 hold. Use the independent
high-position exclusion in §2 first. For \(1\le t\le8\),
we have \(9^t<X\), hence \(m-j\ge7\). Therefore
\[
 |q|\le65536+9^8 X(X+1)/(128P)<524288.
\]
The checker uses 43,692 consecutive terms of each progression
of step 24, starting with the least nonnegative class
representative minus \(24\cdot21846\). This contains the
entire required range.

**FINITE-EXACT.** Take the periods \(R=720,5040,65520\).
At each stage use every prime \(5\le p<20000\) satisfying
\[
             2^R=1\bmod p,\qquad
             2^{2^{32}}=2^{2^{44}}\bmod p.                    \tag{3}
\]
The second condition permits reduction of \(n\) to
\(33,\ldots,44\) by repeated squaring. This reduction works
modulo 9 as well. Lift the odd \(j\)'s from one period to
the next. At \(j=1\bmod720\) include **all three** possible
residues of \(q\bmod8\) to cover both small and large \(j\).
For each sign pair and each progression retain only tuples for
which the right side of (1) or (2) is a square modulo each prime,
including zero. There are 23, 42 and 70 primes cumulatively.
The last stage is empty on both sides. This proves the first
exclusion, using the first positive time only at a fixed head.

## 2. An independent projection near the upper end of the label

Set \(b=m-j\). Multiplying (2) by \(2^b\) and using
\(X^2=P-1\) gives an integer \(Q\) with
\[
       2^b r^2=QP+s9^t(\delta X-1),\qquad Q=2^b q+s9^t .
\]
The new signed term has absolute value below \(P\) when
\(9^t<X\). Hence \(0\le Q\le2^{16+b}\).
For \(1\le b\le6\), reduction modulo \(2^{b+3}\) gives
\[
                  Q\equiv 2^b+s9^t\pmod{2^{b+3}}.
\]
This is an odd class. There are exactly 8192 candidates for
each choice of the class. This projection does not need a
first-hit condition.

**FINITE-EXACT.** Use (3) with \(2^R=1\) replaced by
\(9^R=1\) and \(R=360,2520,32760\), giving 17, 35 and 53
primes cumulatively. Reduce \(t\) modulo
\(\operatorname{lcm}(R,2^b)\). The extra factor in the period
suffices because \(9^{2^b}=1\bmod2^{b+3}\) by repeated
squaring. For each tuple require
\(2^{-b}(QP+s9^t(\delta X-1))\) to be a square locally.
All tuples are eliminated, even allowing both parities of \(b\).

## 3. Earlier Fermat factors on the minus shape

At \(\delta=-1\), take the first positive head at the specified
position. Going to an earlier time only decreases \(2^j9^t\).
Thus \(|q|<2^{22}\) by (2) and the threshold \(2^{21}X\).
Positive \(q\) must equal 5 modulo 6. If \(q<0\) then \(s=1\)
and the head parity gives \(q=1\) or \(3\bmod8\).
Combined with \(q=2\bmod3\), the negative candidates are
\(-7,-13\bmod24\).

Every odd divisor \(D>1\) of an earlier \(F_e=2^{2^e}+1\)
with \(1\le e\le12\) divides \(X-1\), since
\(2^{e+1}\mid m\). Consequently
\[
                       r^2=2q\pmod D.
\]
This is independent of both exponents \(j,t\).
Reject a candidate if the Jacobi symbol \((2q/D)\) equals
\(-1\). Keep the zero symbol. This test needs no primality
assertion about \(D\).

**FINITE-EXACT.** The checker verifies each divisor directly
by modular powering. Through \(e=11\) there are 11 positive and
7 negative candidates. Using also the divisors
\(114689,26017793,63766529\) at \(e=12\) leaves none.
Thus there can be no such first positive head.

## 4. Reproduction and controls

Run the [checker](../04-computation/experiments/fermat_predecessor_head_projections.py).

    python3 -B 04-computation/experiments/fermat_predecessor_head_projections.py

For a local square test \(A h+B\) on a progression indexed by
\(h\), a periodic bit mask tests whether \(A h\) is a square
and is shifted by \(B/A\bmod p\). The checker inverts \(A\)
only when nonzero modulo the prime. Later lifts use direct
square sets, and every middle-stage survivor is independently
tested by Euler's criterion.

The numbers of surviving tuples after the second stage are
as follows. The first-stage counts and full divisor bank are
in the checker.

| Test | Nonzero counts by representative \(n\) |
|---|---|
| Negative times | 39 gives 1, 40 gives 7 |
| First positive time | 39 gives 4, 40 gives 2 |
| Upper end of the label | 38 gives 1, 39 gives 2, 43 gives 1 |

For example, in (1) at \(n=39\), the tuple
\((q,j,\delta,s)=(26832881,3807,1,-1)\) passes the first
two stages. The last stage checks every compatible lift of
the exponent. No modular evaluation of \(3^{L/2}\) at a new
Fermat index is involved.
