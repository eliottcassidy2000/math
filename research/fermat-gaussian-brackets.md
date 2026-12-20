# One possible run position across a two-sided tripling window

**PROVED.** Write \(k=2^n,\ m=k/2,\ X=2^m,\ P=X^2+1\) and
\(J=1+X\). For \(k\ge4096\), suppose a residue \(y\) satisfies
\(y^2\in J\langle2\rangle\bmod P\). In the entire rectangle
\[
                -k/16\le t\le k/16,\qquad i\bmod k
\]
there is **at most one distinct head** of a constant binary run of length
\(m-\lfloor k/40\rfloor\) in \(3^t y/P\) modulo one. Its occupied
times form an interval, with exact ordinary integer tripling between hits.
This improves the [two-head bound](fermat-dyadic-collision-bound.md)
under the square hypothesis, allows shorter runs and doubles the time span.
No finite sieve enters the one-head assertion.

For \(n\ge33\) and the original length \(m-8\), this excludes **any**
pair of hits bracketing zero, including different heads and arbitrary
starting positions. Indeed a single head forces a hit at zero, contrary
to the [sieved central bound](fermat-predecessor-run-gap.md).
Here \(y=3^{2^k/(8k)}\) is the actual predecessor if we are testing
Fermat primality. Its square would have the required shape at a prime
by the [two-term test](fermat-double-sign.md).

## A small Gaussian representation is impossible

Write \(\mathrm i\) for the imaginary unit. Evaluate Gaussian integers
modulo \(P\) at \(\mathrm i=X\), legitimate since \(X^2=-1\bmod P\).
Let \(Z=F+\mathrm i C\) with integers \(F,C\) not both even. Suppose
\[
        a^2 Z^2\equiv b^2 2^v J \pmod P
\]
under this evaluation, with \(a,b\) positive odd integers, \(v\) any
integer. Then
\[
              \boxed{\quad \max(a^2(F^2+C^2),b^2)\ge X/8.\quad}        \tag{1}
\]
Otherwise reduce \(2^v J\) to \(\sigma 2^j(X+\delta)\) with
\(0\le j<m\) and signs \(\sigma,\delta\). Form
\[
 U+\mathrm i V = a^2 Z^2(\delta-\mathrm i).
\]
Both coefficients have absolute value less than \(X/4\). We obtain
\[
                  U+XV=\sigma 2^{j+1} b^2                              \tag{2}
\]
as an **integer equality**, since the left magnitude is less than
\((X+1)X/4\), the right less than \(X^2/8\), and they agree modulo \(P\).
In opposite parities \(U=a^2[\delta(F^2-C^2)+2FC]\) is odd, impossible.
For two odds \(U\equiv2\bmod4\), forcing \(j=0\). Now the right
magnitude is below \(X/4\), so \(V=0\). But the norm gives
\(U^2=2[a^2(F^2+C^2)]^2\), impossible for a nonzero Gaussian integer.
The factor \(\delta-\mathrm i\) exposes parity even for large \(j\).

## Producing the representation from two heads

More generally take integers \(T,c\ge0\) with
\[
                    2^{4c+8}3^{4T}< X.                                  \tag{3}
\]
Use times \([-T,T]\), threshold \(H=2^c X\), length \(m-c\).
The displayed rectangle satisfies (3) since \(3^{17}<2^{27}\)
and \(4c+8+4T(27/17)\le k/10+8+27k/68< k/2\).
A head means the centered representative
of \(2^i3^t y\) is odd with absolute value at most \(H\).
This is the normalized form of a run, since \(P/2^{m-c}=H+2^{c-m}\)
and one can divide an even representative by two, shifting one digit
back until odd. Changing \(i\) by \(k\) only negates it.

Take hits at \(t_1\le t_2\), with \(h=t_2-t_1\) and forward head
difference \(d\in[0,k)\). Adjust the second sign to write their
odd representatives as \(r,s\) with
\[
              w=3^h r,\qquad 2^d w\equiv s\pmod P .
\]
Since \((3^h+1)H<P\), at \(d=0\) this gives \(s=w\) with the same
choice of index. Every intermediate representative is then odd and
small. For \(d>0\) write \(e=d-m\) and take the two **odd** integers
\[
       A=(2^d w-s)/P,\qquad B=(w+2^{k-d}s)/P.
\]
Integrality of the second follows from \(2^k=-1\bmod P\).
The exact identities are
\[
             w=A2^{k-d}+B,\qquad s=B2^d-A .
\]
With \(M=2^c\), the size bounds are
\[
       |A|\le 2^e M3^h+M/X,\qquad
       |B|\le 2^{-e}M+M3^h/X .
\]
Both error terms are below \(1/2\), and neither integer vanishes.
Thus \(D=2^{\max(e,0)}\le2M\) and
\(E=2^{\max(-e,0)}\le2M3^h\).
Set \(C=EA,\ F=DB\). Then \(Dw=CX+F\), at least one of
\(C,F\) is odd, and both magnitudes are at most \(4M^2 3^h\).

Apply (1) with \(a=3^{\max(-t_2,0)}\) and \(b=3^{\max(t_2,0)}\).
Indeed \(w\) equals the first rotation of \(3^{t_2}y\) modulo \(P\)
and \(D\) is dyadic. But \(h+\max(-t_2,0)\le 2T\) gives
\[
 a^2(F^2+C^2)\le 32M^4 3^{4T}<X/8,\qquad b^2<X/8 .
\]
This contradicts (1). The proof includes simultaneous hits.

## What forcing the bracket would require

**PROVED for arbitrary nonzero seeds.** For the original threshold
\(H=256X\) in this window a strict bracket with the **same head**
exists exactly when some centered \(z=2^i y\bmod P\) is odd,
\(3\mid z\) and \(3|z|\le H\). Necessity follows from the ordinary
tripling interval. Conversely \(z/3,3z\) work at times \(-1,1\).
For **different heads**, the construction above produces a small
Gaussian representation even if the center has no hit. Either
case would exclude primality for the actual seed at \(n\ge33\).

The [Rule 90 coordinates](fermat-rule90-tripling.md) read each run
as \(m-c-1\) adjacent zero XORs. For the affine Collatz branch
\(x\mapsto(3x+1)/4\), the displacement \(x-1\) multiplies by
\(3/4\), so the same reading is made at \(i+2t\) in displacement
coordinates. The change of coordinates alone supplies no hits.
**OPEN** whether a strict bracket occurs on the actual base-three
orbit for every \(n\ge33\).

## Checks

[Reproduce](../04-computation/experiments/fermat_gaussian_brackets.py)
with either command.

    python3 -B 04-computation/experiments/fermat_gaussian_brackets.py
    python3 -OB 04-computation/experiments/fermat_gaussian_brackets.py

**FINITE-EXACT.** The checker independently compares maximal run
starts against odd centered representatives on all rotations and
all integer times from \(-k/16\) through \(k/16\). For the true seeds
it gives the maxima below. These small cases are outside the claim
at \(n\ge33\).

| \(n\) | negative times | zero | positive times | \(m-8\) |
|---:|---:|---:|---:|---:|
|5|4|7|11|8|
|6|8|6|7|24|
|7|10|6|11|56|
|8|9|7|11|120|
|9|12|11|14|248|
|10|15|12|19|504|
|11|17|10|17|1016|
|12|20|19|19|2040|

For a hostile control take \(k=4096,8192\), \(w=1001X+B\)
with \(B=1,13\) respectively. The seed \(w/3\) has exactly one
head at \(-1\) (index zero), none at zero and exactly one at
\(1\) (index \(m\)), at the original threshold. It fails the
square hypothesis. Seeds 1 and 3 separate a central hit alone
from a same-head strict bracket. The checker also exercises
\(d-m=-4,\ldots,4\), verifies the square hypothesis for the actual
seeds at \(n=3,4\), and checks (1) in the box
\(|C|,|F|\le6,\ a,b\in\{1,3,5\}\) at those indices.
