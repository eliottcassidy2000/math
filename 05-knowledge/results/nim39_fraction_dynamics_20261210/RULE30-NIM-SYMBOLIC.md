# A symbolic doubled table detects the exact cost of a late discrepancy

**PROVED.** A variation of the [four binary tables](../../../research/rule30-west-doubling.md)
has a finite formula at every eligible width. Its eventual excess, if bounded,
is exactly twice the joint recurrence order. A discrepancy after an exactly
predicted prefix costs one pivot per added date until a new recurrence
takes over or the table fills.

**OPEN.** Whether the single-seed Rule 30 center ever escapes every fixed
bound remains unknown. This changes the observable. Its numbers do not
upgrade the four original binary ranks.

## Construction

Take any binary word of length \(N\) beginning with 1. Write \(C\) for its
series, \(B_j=c_jc_{j+1}\) for \(0\le j<N-1\). As in
[§2](../../../research/rule30-west-doubling.md#2-the-observable-and-the-quantitative-transfer),
\(J(m)\) is the least \(j\) for which a single denominator \(S(0)=1\)
of degree at most \(j\), with two numerators of degrees below \(j\),
predicts \(C,B\) through lengths \(m,m-1\), respectively. Set \(J(0)=0\).

Use independent indeterminates \(t,\lambda\) over \(\mathbb F_2\). Put
\[
 W(u)=\sum_{i\ge0}u^{2^i},\qquad
 D=t^{-1}W(t^2z),\qquad D^2+t^{-1}D=z,
 \qquad E=\lambda C+B,\qquad G=C+D E.
\]
Only the first \(N-1\) bits of \(E\) affect \(G\bmod z^N\). For the
singleton orbit this also gives an exterior encoding. In the notation
of [§1](../../../research/rule30-west-doubling.md#1-where-the-zero-west-enters)
recover \(A=1+zM+zY_1,\ C=A/(1+z),\ B=(G_0+A)/D_0\).
Reading the old exterior identity through length \(N+1\) suffices since
\(D_0\) starts at order two. This uses the zero western initial condition.

Form the \((N-d+1)\times 2d\) matrix with rows
\[
    \big((G_{n+i})_{0\le i<d},\ ((G^2)_{n+i})_{0\le i<d}\big),
    \qquad 0\le n\le N-d .
\]
One can equivalently use connected differences of these rows and retain
one raw row. The square is Frobenius, so both exponents and coefficient
degrees double. Take rank over \(\mathbb F_2(\lambda,t)\) and subtract
\(d\) to get \(e(N,d)\).

**Theorem.** For \(d\ge1\) and \(N\ge12d+2\),
\[
 \boxed{e(N,d)=\min\left(d,\ \min_{0\le m\le N}
                          \{2J(m)+N-m\}\right).}                 \tag{1}
\]

The sparse powers in \(W\) mark a second coordinate. Substitution
\(z=u/t^2\) separates it from the unknown word. The extra parameter
\(\lambda\) prevents loss of the center's highest numerator coefficient
when its adjacent products have smaller degree.

## Upper bound

Reverse each length-\(d\) column filter. A kernel vector is exactly a triple
\[
 P+QG+RG^2=0\pmod{z^N},\qquad
 \deg_z P\le d-2,\quad \deg_z Q,\deg_z R\le d-1 .              \tag{2}
\]
Indeed \(P\) cancels the coefficients below \(d-1\), uniquely.
Use degree \(-\infty\) for zero.

A joint approximant \((U,V)/S\) of order \(j=J(m)\) gives
\(X=(U+D T)/S\), \(T=\lambda U+V\), agreeing with \(G\)
through length \(m\). Its relation has coefficients
\[
  (U^2+t^{-1}UT+zT^2,\quad t^{-1}TS,\quad S^2).                 \tag{3}
\]
Their respective degrees are at most \(2j-1,2j-1,2j\).
Multiply by \(z^{N-m}\) and take all shifts through multiplier degree
\(d-1-2j\) inclusive. This gives at least
\(\max(0,d-2j-(N-m))\) independent kernel vectors via the last component.
This direction holds for any \(N\ge d\).

## A missing pivot reconstructs both rational streams

Suppose (2) has a nonzero solution. Clear its parameter denominators so
\(P,Q,R\in F[t,z]\), \(F=\mathbb F_2(\lambda)\). Let \(K\) be the
greatest \(t\)-degree among the three and denote \(t\)-coefficients by
subscripts, using zero for missing indices. Extend the binary word
arbitrarily. With \(Z=C^2+zE^2\) the residual in (2) is
\[
   F_0+W(t^2z) H_0,\qquad
   F_0=P+QC+RZ,\quad H_0=t^{-1}QE+t^{-2}RE^2.
\]
Here \(F_0,H_0\) name series, not individual parameter coefficients.

Multiply by \(t^{-K}\) and substitute \(z=u/t^2\). At \(t^{-j}\)
the result is \(f_j(u)+W(u)h_j(u)\), zero modulo \(u^N\), with
\[
 f_j=\sum_{0\le 2n\le j}
       [z^nt^{K-j+2n}]F_0\ u^n
\]
and the same formula for \(h_j,H_0\). Both degrees are at most
\(\lfloor j/2\rfloor\). The polynomial
\(f_j^2+f_jh_j+u h_j^2\) has order at least \(N\) by multiplying by
the conjugate with \(W+1\). Its degree is at most \(j+1\).
Thus for \(j\le N-2\) both polynomials vanish identically. Indeed
\(W^2+W=u\) has no rational root since a rational function of the form
\(w^2+w\) cannot have a simple pole at infinity.

Put \(L=\lfloor N/2\rfloor-1\ge6d\). The preceding identities give
the top two coefficients of \(F_0\) and the coefficients of
\(t^{K-1},t^{K-2}\) in \(H_0\) through length \(L\), since
\(2(L-1)+2\le N-2\). As \(E(0)\ne0\), we get \(Q_K=0\) identically
and, writing \(r=R_K,p=P_K,q=Q_{K-1},r'=R_{K-1},p'=P_{K-1}\),
\[
       rZ=p,\qquad rE=q,\qquad q C=p'+r'Z\pmod{z^L}.            \tag{4}
\]
We have \(r\ne0\) by maximality of \(K\), and \(q\ne0\).
Both have the same order \(v\le d-1\).

From (4), \((rC)^2=rp+zq^2\bmod z^L\). The polynomial on the
right has degree at most \(2d-1<L\). It is an exact square \(x^2\)
in \(F[z]\), by reading the coefficients of \(rC\) through length
\(\lceil L/2\rceil\). Hence \(\deg x\le d-1\).
Also \(qx=rp'+r'p\) exactly. The difference has degree at most
\(2d-2\) and order at least \(\lceil L/2\rceil\) by (4).
It follows that \(q(rC+x)=0\bmod z^L\). Consequently
\[
 C_*=x/r,\qquad E_*=q/r,\qquad C_*^2+zE_*^2=p/r
\]
agree with \(C,E,Z\) through at least \(L-2v\) terms.

Write \(G_*=C_*+D E_*\). Every triple (2) vanishes exactly at
\(G_*\). To see this, multiply its value by \((r/z^v)^2\).
This gives \(a+bD\) with polynomial coefficients of degrees at most
\(3d-3-2v\), using the three fractions above. Its order is at least
\(L-2v\). Its norm \(a^2+t^{-1}ab+zb^2\) has at least that order
and degree at most \(6d-5-4v<L-2v\). Irreducibility follows again
from the simple pole of \(t^2z\) at infinity. The asserted exact
vanishing follows. In particular every nonzero triple has \(Q,R\ne0\)
since \(G_*\) is separable quadratic with \(E_*\ne0\).

For one such triple subtract its evaluations at \(G,G_*\).
Writing \(\Delta=G+G_*\), we obtain
\(\Delta(Q+R\Delta)=0\bmod z^N\). The second factor has order
\(\operatorname{ord}_z Q\le d-1\) since \(\Delta\) already vanishes
through length \(L-2v>d\). Thus
\[
      m=\min(N,\operatorname{ord}_z\Delta)\ge N-d+1 .
\]
The coefficients of \(t^0,t^1\) in \(G,G_*\) show
\(C_*=C\bmod z^m\), \(E_*=E\bmod z^{m-1}\), since \(D=tz+\cdots\).

## Descent and exact kernel dimension

The pair \(C_*,E_*+\lambda C_*\) has common denominator and numerator
degrees at most \(d-1\) over \(F\) after cancelling \(z^v\).
It has a binary representation with the same degree bounds. Indeed
matching the two binary prefixes through lengths \(m,m-1\), with
denominator constant one, is a linear system over \(\mathbb F_2\).
Solvability descends by elimination. The resulting fractions are
unique because cross-products have degree at most \(2d-2<m-1\).

Write this reduced binary pair as \((U,V)/S\), with
\(\gcd(U,V,S)=1\). Let \(T=\lambda U+V\) and
\(j=\max(\deg S,1+\deg T)\). Then
\(\deg T=\max(\deg U,\deg V)\), hence \(j\ge J(m)\).
The relation (3) for \(G_*\) is primitive. At any root of \(S\)
in an algebraic closure of the binary field, \(T\ne0\). If \(U\)
vanishes there then \(zT^2\ne0\) there. Otherwise the
\(t^{-1}\) coefficient in the first component is nonzero.
Thus no root of \(S\) divides all components.

All triples (2) are polynomial multiples of (3) by irreducibility
and primitivity. Their multipliers have degree at most \(d-1-2j\),
exactly the bound from the last component when \(j=\deg S\), or
from the first when \(j=1+\deg T\), since \(zT^2\) then leads.
The middle component of (3) is a unit at zero.
Thus evaluation of (3) at \(G\) has order \(m\) if \(m<N\),
and at least \(N\) otherwise, by the same subtraction as above.
The multipliers are precisely those divisible by \(z^{N-m}\)
within the degree bound. Since the kernel is nonzero, its dimension
is \(d-2j-(N-m)\). This proves the lower bound in (1).

## What a plateau would have to do

For a growing sample at fixed width, (1) gives
\[
 e(N+1,d)=\min\{d,e(N,d)+1,2J(N+1)\}.
\]
Thus every odd excess below saturation forces the very next pivot.
An unsaturated flat step pins the common value to \(2J(N+1)\).
For any eligible widths tending to infinity,
\[
   \min\{d,2J(N-d)\}\le e(N,d)\le\min\{d,2J(N)\}.
\]
Consequently a bounded subsequence forces a common eventual recurrence
by monotonicity and finiteness, and then the excess eventually equals
\(2J(\infty)\). The alternative is divergence.

**FINITE-EXACT input, all-width consequence.** The [joint basis
calculation](RULE30-NIM-JOINT-BASIS.md) gives \(3J(m)\ge 2m-23\)
through \(H=2^{24}\) and \(2J(H)=22\,369\,620\).
If \(N-d\le H\), then \(2J(N-d)\ge(44d-38)/3\ge d\) for
\(d\ge1\). Otherwise use monotonicity. Hence every eligible
singleton sample satisfies
\[
                       e(N,d)\ge\min(d,22\,369\,620).
\]
The first unseen obstacle is an even plateau. The symbolic markers
prevent cancellation in the readout. They impose no new physical
restriction on the future center.

## Independent finite witnesses

**FINITE-EXACT.** Run \(\verb|python3 -B rule30_nim_symbolic.py|\)
from this directory. The [checker](rule30_nim_symbolic.py) covers
\(d=1,2,3,4,8,12,16\), each at \(N=12d+2\).
The inputs are the singleton center, every period word of lengths
one through five after two initial ones, and the same construction
with periods \(0,1,01,011,01001\) after flipping one of the last
\(d\) bits. Counting tests with multiplicity gives 671 cases,
466 full and 50 unsaturated with odd excess.

Each upper witness enumerates all binary denominators capable of
giving a value below \(d\) in (1). Each lower witness specializes
\((t,\lambda)=(x,x^2)\) in
\(\mathbb F_2[x]/(x^8+x^4+x^3+x^2+1)\) and exhibits enough pivots.
These two bounds coincide in all cases without invoking the lifting
argument. Specialization can lose rank. On the 146-bit prefix of
\(11(00001)^\infty\) at width twelve, \((x,x+1)\) gives rank 23
while \((x,x^2)\) gives 24.
