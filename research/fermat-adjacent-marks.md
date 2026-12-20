# The extra pair at 1, a third of the interval, and exact Rule 90 weights

**PROVED.** Let \(n\ge3,\ k=2^n,\ P=2^k+1,\ r=\omega(P)\).
On the ordinary integer interval \(1\le y\le(P-1)/2\) mark the
starts in the [fixed-square counts](fermat-fixed-square-counts.md).
Thus \(F_s(y)=1\) when
\[
             y^2\ne0,\qquad y^4=sy^2\bmod P
             \qquad (s=1,27).
\]
Set \(F=F_1+F_{27}\) and extend by zero outside this interval.
All marks have multiplicity one in this word. Keep their positions
before summing. The integer number of adjacent pairs is
\[
              \boxed{C=\sum_y F(y)F(y+1)=2^{r-1}-1.}             \tag{1}
\]
Every pair is at site 1, and no two pairs share a position.
There is a one-bit test even with repeated prime factors:
\(C\bmod2=[P\text{ composite}]\). In fact \(C\) is a string of
\(r-1\) binary ones. The absence of proper powers used here is the
[one-round lemma](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).

This has two refinements. First, precisely one representative of
each pair can be read inside a **shortened first third**. Second,
on an exponentially long time interval and again after **every**
sufficiently large dyadic shift, the number of live sites in the
binary difference evolution is determined exactly by the two
integers \(N_1+N_{27}\) and \(C\).

## Consecutive marks and the Collatz step

For \(p^e\Vert P\), a local start at site \(s\) is either a square
root of zero or a unit with square \(s\). Indeed the two factors of
the defining congruence are coprime locally. All \(p\ge4k+1\).
No mark can belong to both sites since a nonzero local square would
have to equal both 1 and 27. If either of two neighboring marks is
at site 27, take a coordinate where its square is 27. The other
residue is zero, \(\pm1\), or another root of 27 modulo \(p\).
A step of size one would force \(p\) to divide \(27-1,\ 27,\ 27-4\)
or \(4\cdot27-1=107\). None is possible since \(p\equiv1\bmod4k\).

Thus both marks are at 1. Locally the only consecutive possibilities
are exactly \((-1,0)\) and \((0,1)\) modulo the whole prime power.
To see this, at least one position is a unit and is then exactly
\(1\) or \(-1\), forcing the other to be zero.
On the full residue circle the two local choices give \(2^r\)
solutions of \(y(y+1)=0\). Discard \(0,-1\) because they use the
unmarked zero. The remaining starts are paired by \(y\mapsto P-1-y\),
and just one per pair lies in the required half. This proves (1).
A triple would have to be \((-1,0,1)\) everywhere, which is excluded.

Equivalently (1) counts the positive odd roots
\(1<x<P\) of \(x^2=1\bmod P\) under \(x=2y+1\).
There is a literal one-halving Collatz edge at each pair:
\[
        v=\frac y3,\qquad \frac{3v+1}{2}=\frac{y+1}{2}
          \pmod P.
\]
For an odd positive integer realization choose a representative
\(v\equiv y/3\bmod P\), \(v\equiv3\bmod4\), which exists by CRT.
The observations are at \(3v\) and twice its successor, read
modulo \(P\) in the designated half. The lift is chosen independently
for each pair. This statement does not impose a long itinerary on
the integer 27.

## Exactly one contribution inside the first third

Write
\[
 H=(P-2)/3,\qquad T=\lfloor (P+2-\sqrt{2P})/3\rfloor.
\]
The number \(H=(2^k-1)/3\) obeys \(3H+1=2^k\), so it runs straight
to the trivial cycle in the odd Collatz map. It is also the point
where \(y\) and the reflected even root \(P-2y-1\) change order.
The following two counts use only the first \(T\) starts:
\[
 \boxed{
 C=\sum_{1\le y<T} F_1(y)F_1(y+1)
    +\#\{2\le z\le T:z\ \text{even},\ z^2=1\bmod P\}.}          \tag{2}
\]
The second term keeps the target 1 itself in the original half-square
array. Thus both terms can be read while scanning the same starts.

For a pair starting at \(y\le H\), put \(d=P-3y-1\ge1\).
Then \(d(d-1)=2\bmod P\), since
\((3y+1)(3y+2)=9y(y+1)+2\). The equality \(d(d-1)=2\)
would give \(3\mid P\). The quotient \((d(d-1)-2)/P\)
must be positive and even. Thus \(d>\sqrt{2P}\), so
\(y+1=(P+2-d)/3\le T\).

For a pair starting at \(y>H\), put \(d=3y+1-P\ge2\).
Now \(d(d+1)\ge2P+2\) by the same argument. Hence
\(z=P-2y-1=(P-1-2d)/3\le T\) is a positive even root of one.
Conversely each listed even root yields \(y=(P-1-z)/2>H\)
with both marks present. This gives (2).

## Large gaps in the raw word

The following statements need **no hypothesis about primality**.
For distinct positions of \(F\), their absolute difference \(h\)
is a root modulo \(P\) of one of these monic polynomials:
\[
 \begin{aligned}
 G_s(X)&=X^2(X^2-s)^2(X^2-4s) &&(s=1,27),\\
 G_*(X)&=X^2(X^2-1)^2(X^2-27)^2((X^2-28)^2-108).
 \end{aligned}                                                   \tag{3}
\]
Use \(G_s\) for equal sites and \(G_*\) for mixed sites.
At a coordinate where both starts square to zero, so does their
difference. With one such start and the other of square \(s\),
\((h^2-s)^2=0\). For two unit starts of equal square the roots
are equal or opposite. For two unit starts of distinct squares,
squaring the relation for their difference gives
\((h^2-28)^2=108\). These local identities explain the doubled
factors, and the product works even if different factors vanish
at different coordinates.

All complex roots in (3) are real of absolute value less than 11.
The only nonnegative integer roots are \(0,1,2\). A difference of
two cannot occur in our half. Indeed if either mark is at 27,
use a coordinate with that square. A step of two to zero, to a
root of 1, or to a root of 27 would require \(p\) to divide
\(27-4,\ 27-1,\ 27-9\) or \(27-1\), all impossible.
At site 1 a difference of two requires \((-1,1)\) at every
coordinate. This crosses the excluded zero. Therefore
\[
                     h=1\quad\text{or}\quad h>P^{1/14}-11.      \tag{4}
\]
At site 1 alone the exponent improves to \(1/8\).
For squarefree \(P\), taking squarefree parts in (3) gives
\(1/9\) and \(1/5\), respectively.

## Excluding collisions around all dyadic offsets

For \(n\ge33\) put \(B=2^{\lfloor k/784\rfloor-1}\). For every
\(2^t>B+2\), no two marks lie at distance \(2^t+a\)
with \(|a|\le B\). Here \(t\) is a nonnegative integer.
For \(t\ge k\) this follows from the length of the word.

For \(0<t<k\), take \(1\le b\le28\) and an integer \(j\) coprime
to \(b\) with
\[
                    v=bt-jk,\qquad |v|\le k/28.
\]
Such a pair exists by placing the 29 fractional parts of \(it/k\),
\(0\le i\le28\), in 28 equal intervals and reducing the resulting
fraction. With \(v_+=\max(v,0),\ v_-=\max(-v,0)\), the element
\(2^t\bmod P\) is a root of
\[
              Q(X)=2^{v_-}X^b-(-1)^j2^{v_+}.
\]
An alleged collision also makes it a root of \(G(X+a)\) for a
polynomial in (3). Their integer resultant is therefore divisible
by \(P\). This uses only the fact that evaluation at the common
root annihilates both polynomials, or the adjugate identity for
the Sylvester matrix.

The resultant is nonzero. Any common complex root would be real
and in \(\mathbb Q(\sqrt3)\), with magnitude \(2^{v/b}\).
In that field a real number of this shape is rational: for even
\(b\) the only possible nontrivial conjugate is its negative,
which would make it a rational multiple of \(\sqrt3\), impossible
by the valuation at 3. For odd \(b\) there is only one real
root. Hence \(b\mid v\), so \(b\mid k\) since \((j,b)=1\).
If \(b>1\) it is even and \(j\) is odd, leaving no real root.
If \(b=1\) then \(j=0\) or 1. At \(j=0\) the root is \(2^t\)
and \(2^t+a>2\), beyond the integer roots. At \(j=1\) the root
is \(-2^{t-k}\), a nonintegral rational, impossible for the
monic integer polynomial \(G(X+a)\).

On the other hand \(G(X+a)\) is monic of degree at most 14.
Multiplying the absolute values of \(Q\) on its roots gives
\[
              |\operatorname{Res}|
        \le \big(2^{k/28+1}(B+11)^{28}\big)^{14}<2^k .
\]
For the last step \(B+11<2^{\lfloor k/784\rfloor-1/2}\).
This contradicts divisibility by \(P\).

## Exact Nim weights across the bands

Represent \(F\) by a polynomial over \(\mathbb F_2\), with a monomial
for each marked position. Write \(D=1+X\) for the binary difference
operator on the staggered Rule 90 lattice, \(w(a)\) for the number
of set bits of a nonnegative integer, and
\(W(u)=|\operatorname{supp}(D^u F)|\). Put \(N=N_1+N_{27}\).
The previous gap results give two exact identities:
\[
 \begin{aligned}
 W(u)&=(N-2C)2^{w(u)}+C\,2^{w(u+1)}
                       &&(0\le u\le P^{1/14}-12),\\
 W(2^t+u)&=2W(u)       &&(0\le u\le B,\ 2^t>B+2).
 \end{aligned}                                                    \tag{5}
\]
In the first range the initial singletons and adjacent pairs have
disjoint output intervals by (4). A singleton emits a Pascal row
and a pair emits the next row. Factorization over the set bits gives
the two weights. For the second identity the Frobenius step creates
two copies at separation \(2^t\), disjoint by the preceding
resultant estimate.

For example, for any \(j\ge2\) with \(2^j-1\le B\) one gets
\[
 \begin{split}
 W(2^j-1)&=(N-2C)2^j+2C,\\
 [W(2^j-1)]_1&=[W(2^t+2^j-1)]_2
                    =[P\text{ composite}]\qquad(2^t>B+2),
 \end{split}
\]
where \([x]_i\) is bit \(i\) counted from zero. By the
[one-mask theorem](fermat-mask-at-one.md) this bit is one precisely
when the first Pascal mask fails. The second site can be dropped
from all these weight tests by replacing \(F,N\) with \(F_1,N_1\).

**OPEN.** The same conclusions on these bands hold for the synthetic
singleton word at every width, with \(N=1,C=0\). Hence the growth
or consistency of the shifts alone cannot force a pair. The
remaining assertion is the existence of a consecutive pair for
the actual initial condition, or equivalently a nonzero term in (2).

## Controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_adjacent_marks.py)
takes \(F_3,F_4\), the complete decompositions at \(F_5\) through
\(F_9\), and auxiliary moduli including repeated prime powers.
It computes the raw words two ways at small controls. At larger
Fermat numbers it constructs all allowed starts by local roots and
CRT. It tests the gap polynomials at all pairs, every dyadic center
in the word, the shortened count, and exact Pascal weights for the
specified small rows. The infinite-width band follows from the
proof alone.

    python3 -B 04-computation/experiments/fermat_adjacent_marks.py

SHA-256 of checker and standard output, respectively

    099fe48e86ac6bb42633783328881ea80df755083c18985a1d3f4ac17df8064d
    c195ad993306ca0c946f3fb01f8f5729243c0232e5b08739061f36cdf7c2716a
