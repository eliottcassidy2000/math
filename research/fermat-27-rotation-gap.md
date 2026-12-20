# Binary runs at all 27 trajectory sites and their mixed translates

**PROVED with a finite sieve.** Let \(n\ge33,\ k=2^n,\ m=k/2\),
\(X=2^m,\ P=X^2+1,\ J=1+X,\ H=\langle2\rangle\bmod P\).
Use \(|\cdot|_P\) for distance to zero and assume \(y^2\in JH\).
Let \(A\) consist of the 42 odd terms of the accelerated trajectory
from 27, including 1. Then
\[
 \boxed{\quad |2^i b y|_P>16\sqrt P\quad
 (i\in\mathbb Z,\quad
 b\in A\cup27A\cup\{3^t:0\le t\le128\}).\quad}                \tag{1}
\]
This is a set of 209 multipliers. The earlier
[tripling window](fermat-predecessor-tripling-windows.md) already
covered every rotation through two triplings and a growing
rectangle of later ones. Its sufficient inequality at time three
allows \(2^j729\le256X\), leaving out \(j=m-1\).
The moving quotient below allows \(2^j b^2\) to be much larger
than \(X\).

For each rotation write
\[
              (2^i y)^2=s2^j(X+\delta)\pmod P,\qquad
              s,\delta\in\{-1,1\},\quad 0\le j<m
\]
as in the earlier window. We also get the following strip with
growing time, complementary to its low-\(j\) range.
\[
   b=3^t,\quad t\ge0,\quad 9^t\le X,\quad m-8\le j<m
             \quad\Longrightarrow\quad |2^i b y|_P>16\sqrt P.   \tag{2}
\]
This does not cover every rotation at unrestricted times.

## Why these multipliers

If \(P\) is prime the actual \(y=3^{(P-1)/(8k)}\) has
\(y^2\in JH\) by the [half-return identity](fermat-double-sign.md).
The odd power \(y^3\) also satisfies the same condition, since
\(J^2\in H\). In the [quadratic product at 27](fermat-27-synthesis.md)
the six height arguments at the site \(x\) are
\[
             x,\quad yx,\quad
             27yx,\quad27y^2x,\quad27y^3x,\quad27y^4x.
\]
Thus for all 42 sites \(x\in A\), (1) simultaneously excludes a
constant binary run of length \(m-4\) on each of the three
odd-power arguments, including across the complement seam.
Indeed a run in the expansion of the residue divided by \(P\)
would imply a rotated distance below
\(P/2^{m-4}=16X+16/X<16X+1\). Integrality contradicts (1).
The restrictions concern the actual binary digits before any
height flips. They do not determine their popcount parity.

## Center the quotient before taking residues

Set \(B=b^2,\ Y=2^jB,\ r=|2^iby|_P\). Both (1) and (2)
have \(B\le X\). A violation gives
\[
        r^2=qP+sY(X+\delta),\qquad r^2\le256P.
\]
The integer \(q\) is nonzero because \(X\) is an even square,
its odd neighbors are nonsquares and their odd parts cannot be
made into squares by multiplying by \(2^jb^2\).

Put \(\beta=m-j\),
\(D=\lfloor B/2^\beta\rfloor\), \(u=B\bmod2^\beta\), and
**shift the quotient** to \(h=q+sD\). Then
\[
 \frac{Y(X+\delta)}P-D
       =\frac{u}{2^\beta}+
            \frac{B(\delta X-1)}{2^\beta P}\in(-1,2).
\]
Thus \(-1\le h\le257\) for every case, including negative
original quotients with arbitrarily large absolute value.
Equivalently the square condition becomes
\[
           r^2=hP+s\,2^{-\beta}\{uP+B(\delta X-1)\}.           \tag{3}
\]
This equality is rational over the integers and valid modulo
each odd test prime. For (2) the only low binary data about
the growing power \(9^t\) are its last \(\beta\le8\) bits.

## Exhaustion

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_27_rotation_gap.py)
works through periods \(R=720,5040,65520\). At each stage
test every odd prime below 20,000 with \(2^R=1\), requiring also
\(3^R=1\) for (2). The respective lists have sizes \(24,43,71\)
and \(15,31,51\). The periods divide the next ones and
\(2^{32}=2^{44}\bmod R\) for each. Thus phases \(n=33,\ldots,44\)
cover all \(X\) residues needed. Every test prime is coprime to
\(P\) by the order of 2 at divisors of \(P\).

For (1), fix the multiplier and both signs. When \(D=0\) test all
\(j\bmod R\), using \(r^2=hP+s2^j B(X+\delta)\) and omitting
\(h=0\). Lift each survivor through all compatible \(j\) at
the next stage. When \(D>0\) just enumerate
\(1\le\beta\le\lfloor\log_2 B\rfloor\) and omit \(h=sD\).
No further angular lifts are needed there.

For (2), enumerate \(1\le\beta\le8\), both signs and
\[
 t\bmod\operatorname{lcm}(R/2,\max(1,2^{\beta-3})).
\]
For \(\beta<3\) the second argument is one. The code verifies
periodicity modulo \(2^\beta\) directly. This captures (3) at all
the odd test primes as well. Lift the survivors through all
compatible times at each new stage. For this test we can even
keep the potential \(q=0\) candidates.

In both tests each set of allowed \(h\)'s is a 259-bit mask.
For \(r^2=(h+c)P\bmod p\), use the periodic mask for
\(a^2/P\bmod p\), starting at \(c-1\) and including zero as
a square. Intersect the masks over all primes. The last stage
leaves no bits. In the output each triple counts surviving
tuples including the quotient after each period. The two earlier
primes outside the theorem provide positive controls for the
same mask construction.

    python3 -B 04-computation/experiments/fermat_27_rotation_gap.py
    python3 -OB 04-computation/experiments/fermat_27_rotation_gap.py

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
small control n, retained quotients 3 16
small control n, retained quotients 4 3
labels 209
fixed and moving sieve sizes [24, 43, 71] [15, 31, 51]
33 [50, 0, 0] [274, 0, 0]
34 [52, 0, 0] [264, 0, 0]
35 [23, 0, 0] [266, 0, 0]
36 [58, 0, 0] [249, 0, 0]
37 [39, 0, 0] [305, 0, 0]
38 [50, 0, 0] [378, 0, 0]
39 [87, 0, 0] [335, 3, 0]
40 [63, 4, 0] [313, 0, 0]
41 [30, 0, 0] [277, 0, 0]
42 [37, 0, 0] [322, 0, 0]
43 [48, 0, 0] [251, 0, 0]
44 [29, 0, 0] [294, 0, 0]

7889890aa5918703df8702feb6f647822cc2e152bd89f22ff21f05666a7f90f1 fermat_27_rotation_gap.py
75b97f46cbefd7161eff494b4ec6ed159c85277acbdda5c4fbc4dd9963b9a7b1 stdout
```

</details>
