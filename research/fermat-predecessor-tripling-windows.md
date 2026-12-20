# Forbidden runs across consecutive actual Fermat triplings

Write
\[
 k=2^n,\quad m=k/2,\quad X=2^m,\quad P=X^2+1,\quad
 L=(P-1)/(4k),\quad J=1+X,\quad H=\langle2\rangle\pmod P.
\]
For each \(y\) with \(y^2\in JH\) and each rotation \(i\), define
\(j=j(i)\) by
\[
       (2^iy)^2=s2^j(X+\delta)\bmod P,\qquad
       0\le j<m,\quad s,\delta\in\{-1,1\}.
\]
These labels are unique. Multiplying \(J\) successively by
\(X\) gives the four signed shapes, and \(H\) has order \(2k\)
while \(J\) is a unit since \(J^2=2X\).

**PROVED with an exact finite sieve.** For \(n\ge33\), every
integer \(t\ge0\) satisfies
\[
 \boxed{\quad 2^j9^t\le256X
    \quad\Longrightarrow\quad |2^i3^t y|_P>16\sqrt P .\quad}    \tag{1}
\]
Here \(|\cdot|_P\) is distance to zero modulo \(P\).
The [previous run bound](fermat-predecessor-run-gap.md) gives
a stronger constant at time zero. The new window covers **all**
rotations at \(t=0,1,2\) and, simultaneously, the rectangle
\[
             j(i)<m/2,\qquad 0\le t<k/16.                       \tag{2}
\]
Indeed \(9^t<2^{4t}\), and \(j(i)=j(0)+2i\bmod m\), so exactly
\(k/2\) of the \(k\) indices qualify at each time in (2).

For the actual \(y=3^{L/2}\), a prime forces
\(y^2=2^a J\) with \(a\) given by the
[two-term orientation](fermat-double-sign.md). Thus the positions
\(j(i)=(a+2i)\bmod m\) can be selected in advance.
At each of these \(k^2/32\) cells, the binary expansion of
\(3^{L/2+t}/P\) starting after \(i\) digits must change within
its next \(m-4\) digits. A constant block of that length would
put the rotated residue at distance less than
\(16X+16/X<16X+1\), contradicting (1) by integrality.
Equivalently the [Rule 90 state](fermat-rule90-tripling.md#2-the-exact-update-with-carries)
has at least one 1 in the corresponding \(m-5\) comparisons.
On the affine Collatz branch in displacement coordinates,
multiplication by \((3/4)^t\) requires reading position \(i+2t\)
to obtain the same test.

**PROVED using a CITED theorem.** For any fixed \(C,K>0\) and
\(0<\epsilon<1\), for all sufficiently large \(n\),
\[
 2^j9^t\le KX,\quad 9^t\le X^{1-\epsilon}
       \quad\Longrightarrow\quad |2^i3^t y|_P>C\sqrt P.          \tag{3}
\]
This includes the entire rectangle (2) with any fixed \(C\).
The cutoff here is ineffective. **OPEN** whether the actual
tripling sequence ever violates (1) at each \(n\ge33\).
These implications place necessary restrictions on the putative
orbit. Counting the many tested cells does not prove that one
must fail.

## 1. A sieve with both exponents moving

Set \(r=|2^i3^ty|_P\), \(Y=2^j9^t\). Then
\[
                   r^2=q(X^2+1)+sY(X+\delta).                 \tag{4}
\]
The integer \(q\) cannot vanish, since \(X\) is an even square
and its odd neighbors are nonsquares. If (1) fails then
\(-256\le q\le512\), since \(Y(X+1)\le256X(X+1)<257P\).

**FINITE-EXACT.** No such nonzero quotient passes all the following
tests. First, for \(j\ge10\), \(q\) must be a square modulo
\(2^{10}\). For \(t\ge4\), \(2q\) must be a square modulo
\(3^8\). Indeed \(P/2\) is a unit congruent to 1 modulo 3, hence
a square modulo every power of 3 by simple lifting.
If either test fails, retain only \(j<10\) or \(t<4\),
respectively. These restrictions also apply at every later lift.

Use the successive periods \(R=720,5040,65520\). For each, take
all primes \(5\le p<20000\) for which
\(2^R=3^R=1\bmod p\). They form nested sets of sizes 15, 31 and
51. At that stage require (4) to be a square modulo every
such \(p\), allowing zero. It suffices to take
\[
       n=33,\ldots,44,\qquad j\bmod R,\qquad t\bmod(R/2).
\]
Indeed \(2^{32}=2^{44}\bmod R\) at each stage and multiplying
by 2 continues this identity for the exponent \(m\). The
periods in \(j,t\) follow directly. No lower bound on \(X\)
or upper bound on \(Y\) is used in the modular filters.

The [checker](../04-computation/experiments/fermat_predecessor_tripling_windows.py)
first enumerates \((q,s,\delta,j,t)\) at period 720. With
\(A=X^2+1,\ B=s(X+\delta)\) modulo \(p\), when \(B\ne0\)
it checks the square class of
\[
                 B9^t\big(2^j+qA B^{-1}9^{-t}\big)
\]
using integer bit masks in \(j\), and tests \(qA\) alone when
\(B=0\). At each larger period, lift both exponents through
all compatible residues, retaining the two low-bit restrictions.
The counts in the twelve phases are

| Period | Counts, starting with \(n=33\) |
|---:|:---|
| 720 | 3590, 2956, 3282, 3295, 3651, 2857, 4373, 3413, 3217, 3077, 3712, 2705 |
| 5040 | 0, 2, 2, 2, 3, 1, 4, 3, 3, 0, 3, 4 |
| 65520 | 0 in every phase |

At \(n=39\), for instance, \((-223,1,1,3369,1681)\) passes
the first two stages. Negative quotients cannot be silently
discarded. All survivors at period 5040 are also checked by
Euler's criterion. As controls outside the range, the actual
predecessor seed at \(F_3,F_4\) and its next two triplings
give 24 and 6 small quotients respectively across their rotations.
Reproduce with

    python3 -B 04-computation/experiments/fermat_predecessor_tripling_windows.py

## 2. Why growing powers of 3 cannot sustain a bounded quotient

Suppose (3) fails infinitely often. Equation (4) makes \(q\)
bounded, so pass to fixed \(q,s,\delta\). If \(t\) is bounded
along a subsequence, apply the
[fixed-multiplier theorem](fermat-predecessor-run-gap.md)
to that finite set of multipliers. Hence take \(t\to\infty\).
We will use the
[Schmidt–Schlickewei Subspace Theorem, Theorem C](https://adamczewski.perso.math.cnrs.fr/Monna1.pdf#page=7)
with the primes 2 and 3 in addition to the real place.

We record the needed consequence. On this sequence, no nonzero
rational Laurent polynomial in \(X,Y\) can vanish infinitely
often. Indeed two distinct monomials cannot have a fixed ratio
infinitely often. Different powers of \(Y\) are separated by
their valuations at 3, and equal powers of \(Y\) leave distinct
powers of \(X\). If a relation persists, choose one with the
fewest terms, permitting passage to any infinite subsequence.
Divide by a term to write it as
\(z_1+\cdots+z_h=1\), \(h\ge2\). These rational numbers have
no numerator or denominator primes outside a fixed finite set
\(S\) including 2, 3 and the primes in the coefficients.
At each place in \(S\cup\{\infty\}\), replace a coordinate
form of largest local absolute value by the sum of all coordinate
forms. Fix these choices on a subsequence. The forms at each
place remain independent. By the product formula the product
of their values in absolute value over all places used is
\[
         \prod_{v\in S\cup\{\infty\}}\big(\max_i|z_i|_v\big)^{-1}.
\]
Scaling to a
primitive integer vector changes the product by one, since the
scaling factor uses only primes in \(S\). The displayed product
is then the reciprocal of its maximum ordinary coordinate size.
This size tends to infinity after passage to a subsequence,
since otherwise two monomials have a fixed ratio infinitely
often. The Subspace Theorem with exponent \(1/2\) now gives
a rational dependence among the \(z_i\) on a subsequence,
contradicting minimality.

To finish, first take the case \(Y\le X^{1-\epsilon/2}\).
Then \(q>0\). Expand at the real place
\[
    r=\sqrt q X\left(1+X^{-2}+(s/q)Y(X+\delta)X^{-2}\right)^{1/2}.
\]
The part after 1 inside the parentheses is \(O(X^{-\epsilon/2})\).
Truncation through any fixed degree \(d>8/\epsilon\) gives
a Laurent polynomial \(F_0(X,Y)\) with real algebraic coefficients
and error \(O(X^{-3})\).

In the other case \(Y>X^{1-\epsilon/2}\), the bound on \(9^t\)
forces \(2^j>X^{\epsilon/2}\). At the 2-adic place write
\[
      r^2=q(1+v),\qquad v=X^2+(s/q)Y(X+\delta).
\]
Now \(|v|_2=O(X^{-\epsilon/2})\). For large \(X\) the square-root
series converges over \(\mathbb Q_2\), since its degree-\(a\)
coefficient has 2-adic absolute value at most \(4^a\).
In particular \(q\) has a square root there. On a subsequence
choose its sign so that \(r=\sqrt q(1+v)^{1/2}\).
The same truncation degree gives a polynomial \(F_0\) with
2-adic algebraic coefficients and error \(O(X^{-4})\).

In either case form a vector of \(r\) and the distinct monomials
of \(F_0\), including 1 once. At all three places use coordinate
forms except that the first form at the approximation place is
\(r-F_0\). Every monomial contributes product one because its
only primes are 2 and 3. The other values of \(r\) at finite
places are bounded by one, and at infinity \(r=O(X)\).
Thus the product is \(O(X^{-3})\). Multiplying the vector by
a sufficiently high fixed power of \(X\) clears denominators
without changing that product. The resulting integer coordinates
are at most a fixed power of \(X\) since \(Y\le KX\).
The Subspace Theorem yields a rational linear relation along
a subsequence. It must involve \(r\) by the consequence proved
above. Solving for \(r\) and squaring gives a Laurent polynomial
relation with (4). This polynomial is nonzero, since the highest
\(Y\)-degree of any Laurent square is even whereas (4) has
degree one. This final contradiction proves (3).
