# How many binary blocks would an extra pair need?

**PROVED.** At \(n=33\) each member of any
[adjacent pair](fermat-adjacent-marks.md) in the actual word at
1 and 27 would require at least **15 signed powers of two**.
Even 13 freely placed blocks of 20 bits cannot cover it.
Every additional representation \(F_{33}=x^2+y^2\) would need
at least **16 signed powers in total** for the two legs.
The estimates grow with the index. This is an obstruction to
constructing a witness by a small number of near doublings.

The same proof gives the exact Rule 90 weight on all times whose
bits fit in five arbitrary blocks of length 11, for every \(n\ge33\).
Two features of the proof matter. We approximate the *span* of the
exponent errors including zero. And we lift a ratio, so we get
to normalize one of the dyadic places for free.

## A simultaneous lifting bound

Use \(n\ge3,\ k=2^n,\ P=2^k+1\). Take \(d\ge1,\ s\ge1\), and put
\[
   b_*=\left\lfloor\frac{(2d(1+1/s))^s}{s+1}\right\rfloor,\qquad
   J=\left\lfloor\frac{k}{d(s+1)b_*}\right\rfloor .
\]
Assume \(J\ge1\), hence \(b_*<k\).
Consider a monic integer polynomial \(G\) of degree **at most**
\(d\), with all roots in \(\mathbb Q(\sqrt3)\) of absolute value
at most \(R\ge1\). Suppose
\[
  G(h)=0\bmod P,\qquad h\not\equiv z\bmod P
       \quad\text{for every integer root }z\text{ of }G.
\]
Write an arbitrary projective expression
\[
   h=U/V\bmod P,\qquad
   (U,V)=\sum_{j=0}^{s}(u_j,v_j)2^{t_j},
   \quad (V,P)=1,\quad u_j,v_j,t_j\in\mathbb Z .
\]
Negative powers use the inverse of two. Then
\[
               \boxed{\ \sum_j(|u_j|+R|v_j|)\ \ge 2^J.\ }       \tag{1}
\]
There is no restriction on the span or signs of the original places.
For example with \(V=1\) we can use \(s\) arbitrary blocks besides a
constant. A sufficient simplification of the scale is
\(J\ge\lfloor k/(3d(2d)^s)\rfloor\), by \((1+1/s)^s<3\).
For \(d=2\) and \(s=\lfloor(1/2-\epsilon)n\rfloor\) with fixed
\(0<\epsilon<1/2\), even the allowed block lengths grow exponentially in \(n\).

### Approximate all places with one denominator

Translate the exponents by \(-t_0\), so \(t_0=0\). Let
\(H=ks/(d(s+1))<k\). There are \(1\le b\le b_*\) and integers
\(j_i\) such that, for \(w_i=bt_i-kj_i\) and \(j_0=w_0=0\),
\[
                   \max_i w_i-\min_i w_i\le H .                \tag{2}
\]
Here is the volume argument including its constant. In dimension
\(s+1\) the lattice of \((b,w_1,\ldots,w_s)\) has determinant
\(k^s\). The open centrally symmetric convex body given by
\(|b|<b_*+1\) and span below \(H\), including 0 in the span,
has volume \(2(b_*+1)(s+1)H^s\). The minimum can be 0 or one
of the \(s\) coordinates. In the latter case integrate its value
from \(-H\) to 0, with the remaining coordinates in an interval of
length \(H\). The volume exceeds \(2^{s+1}k^s\), so a half-size
copy contains two distinct points equal modulo the lattice by
projection onto a fundamental cell. Their difference is a nonzero
lattice point in the body. It has \(b\ne0\) since \(H<k\), and
negating if necessary proves (2).

### Preserve the simultaneous phases

Put \(g=(b,k),\ c=b/g\). Since \(b<k\) and \(k\) is dyadic, \(c\)
is odd. Take \(e\) inverse to \(c\bmod 2k\). With a primitive
\(2g\)-th root \(\zeta\) and \(Z=2^{1/c}>0\), the field
\(K=\mathbb Q(\zeta,Z)\) has degree \(gc=b\). Indeed the two
degrees \(g,c\) are coprime, from the cyclotomic polynomial
\(X^g+1\) and Eisenstein on \(X^c-2\). The corresponding products
of powers form a basis. Consequently the order \(\mathbb Z[\zeta,Z]\)
maps to \(\mathbb Z/P\) under
\(\zeta\mapsto 2^{k/g},\ Z\mapsto 2^e\) since both defining
relations hold there.

Set \(w_-=\min_i w_i\). Replace every \(2^{t_i}\) in the two sums
by the algebraic integer
\[
              L_i=\zeta^{ej_i} Z^{(w_i-w_-)/g}.
\]
This multiplies both residues by the same unit modulo \(P\) since
\(ct_i=j_i k/g+w_i/g\). Every conjugate of each \(L_i\) has
absolute value at most \(2^{H/b}\). Denote the lifted sums by
\(U',V'\). In particular \(V'\ne0\).

The field \(K\) cannot contain \(\sqrt3\). For \(g\ge2\) its
cyclotomic subfield already contains \(i\), so containing \(\sqrt3\)
there would give a primitive cube root of unity, whereas adjoining
one doubles the cyclotomic degree. For \(g=1\) the subfield is
rational. The remaining extension has odd degree in both cases.
Thus \(G(U'/V')=0\) would force a rational root, hence an integer
root \(z\). Reducing \(U'=zV'\) contradicts the hypothesis.
This last step dispenses with any independence assumption about
which signed terms cancel.

### Size and divisibility

Homogenize \(G\) to its actual degree \(d'\le d\).
The nonzero algebraic integer \(T=(V')^{d'}G(U'/V')\) maps to
zero modulo \(P\). Hence \(P\) divides its absolute norm. Indeed
the multiplication matrix on the above basis has a left null
vector modulo \(P\) given by evaluation, with first entry 1.
Multiplication by the adjugate proves the divisibility even at a
composite modulus. With \(S=\sum_i(|u_i|+R|v_i|)\), every conjugate
is bounded by \((S2^{H/b})^{d'}\), by factoring the homogenization.
If \(S<2^J\) the absolute norm is smaller than
\[
                  2^{d(bJ+H)}\le2^k<P,
\]
a contradiction. This proves (1).

## Applications to the actual masks

Write \(F_s\) here for the indicator of a start at site \(s=1,27\)
in the ordinary half interval, \(F=F_1+F_{27}\).
Use \(C=2^{\omega(P)-1}-1\) for the number of adjacent pairs in \(F\).
The following polynomials meet the hypotheses, by the
[adjacent marks and gap polynomials](fermat-adjacent-marks.md#large-gaps-in-the-raw-word).

| Quantity \(h\) | Equation or source | \(d\) | \(R\) |
|---|---|---:|---:|
| First or second member of a pair | \(X(X+1)\) or \(X(X-1)\) | 2 | 1 |
| Any start other than 1 | \(X^2(X^2-s)\) at its site | 4 | 6 |
| Distance above one within a site | same-site equation (3) there | 8 | 11 |
| Distance above one anywhere | all three equations (3) there, as alternatives | 14 | 11 |

The only possible positive integer roots of the distance polynomials
are 1 and 2, and distance two is excluded. The first start 1 is
never in a pair. A cover of the bits of \(h\) by \(s\) intervals
of length \(\ell\) gives coefficients at most \(2^\ell-1\), by
assigning each bit to one covering interval. The same bound works
for a **difference** of two binary submasks of this cover.
With \(V=1\) a cover is impossible if
\[
                    R+s(2^\ell-1)<2^J .                         \tag{3}
\]
These are entries at \(n=33\), still valid at all larger indices.

| \(d\) | \(s\) | \(b_*\) | \(J\) | excluded length \(\ell\) |
|---:|---:|---:|---:|---:|
| 2 | 10 | 247248 | 1579 | 1575 |
| 2 | 11 | 910233 | 393 | 389 |
| 2 | 12 | 3372265 | 97 | 93 |
| 2 | 13 | 12561824 | 24 | 20 |
| 2 | 14 | 47014708 | 6 | 2 |
| 4 | 8 | 4782969 | 49 | 46 |
| 4 | 9 | 34643941 | 6 | 2 |
| 8 | 6 | 6043695 | 25 | 22 |
| 14 | 4 | 300125 | 408 | 405 |
| 14 | 5 | 7137483 | 14 | 11 |

In particular, a gap above one cannot be a signed sum of five
powers. A pair member cannot be a signed sum of fourteen, even
after adding an arbitrary constant of magnitude at most 48.

### A circle and a Collatz obstruction from the same inequality

For any additional representation \(x^2+y^2=P\) take \(x\) odd,
\(y\) even and both positive. Put \(M=2^{k/2}\).
Then \((My)^2=x^2\bmod P\). Moreover \(My\not\equiv\pm x\bmod P\):
we have \(0<x<M,\ 0<y<M\), so \(x<My\) and \(My+x<P\).
Use the homogeneous form \(U^2-V^2\) with \(U=My,V=x\).
Even if \(x\) is a nonunit the proof of (1) still works. There
is no division needed, as both factors \(U'\pm V'\) reduce to
nonzero residues. Multiplication by \(M\) costs only a shift.
Thus a total of 15 signed powers over the two legs is impossible
by the \(s=14\) line. Even 13 blocks of 93 bits **in total**
are impossible, since \(13(2^{93}-1)<2^{97}\) at \(s=12\).
The original point \(1,M\) is excluded from this conclusion
precisely because one lifted factor can vanish.

For the [modular affine branch](fermat-collatz-clock.md)
\(x_i=28(3/2)^i-1\), neither member of a pair can be
\[
                 2^t x_i+\sum_{j=1}^{10}\pm 2^{t_j}\pmod P
                 \quad (0\le i\le58)
\]
with any subset of the ten terms present. Indeed \(2^t x_i\)
uses just two powers with coefficients \(28\cdot3^i,-1\), so
\(S\le28\cdot3^i+12<2^{97}\) at \(s=12\).
This also covers 58 steps from 27 with **arbitrary** choices
of \(x/2\) or \((3x+1)/2\). The numerator over \(2^i\) is
positive and at most \(28\cdot3^i-2^i\), by induction.
Here the threshold grows at least proportionally to \(2^n\)
at fixed block budget. This addresses the positions of pair
members. Hitting a multiplicative coset in the character calculation
is a different predicate.

## Exact Pascal weights beyond isolated powers

Regard \(F\) as a binary polynomial extended by zero, write
\(D=1+X,\ W(t)=|\operatorname{supp}D^t F|\), and let \(w\)
count binary ones. Take any time \(A\) whose set bits fit into
\(s\) intervals of length \(\ell\). For \(u\ge0\) with
\(11+s(2^\ell-1)+u<2^J\) at \(d=14\),
\[
 \boxed{W(A+u)=(N_1+N_{27}-2C)2^{w(A+u)}
                   +C\,2^{w(A+u+1)}.}                         \tag{4}
\]
Indeed outputs from different singleton or pair groups could meet
only if some starting distance above one were the difference
of two submasks of \(A\) plus a perturbation of magnitude at most
\(u\), by \(D^{A+u}=D^A D^u\). This contradicts (1). Each
singleton emits a Pascal row and each pair the next row, proving
(4) even when adding \(u\) carries into a block. For a single
site one can take \(d=8\) with its own counts.

If \(A\) is a multiple of four in the five-block, eleven-bit
family and \(u=3\), the singleton exponent is always higher than the
pair exponent, since
\(w(A+3)=w(A/4)+2>w(A/4+1)\). So bit \(w(A/4+1)\) of \(W(A+3)\) equals
\(C\bmod2=[P\text{ composite}]\), equivalently failure of the
[first Pascal mask](fermat-mask-at-one.md).

**OPEN.** These identities put a growing lower bound on the
complexity of a nontrivial start. They do not imply one. With only
the universal singleton, (4) holds identically at every time, and
the obstruction to every proposed sparse extra start is satisfied.

## FINITE-EXACT controls

Run `python3 -B 04-computation/experiments/fermat_nim_blocks.py`.
The checker computes the table and time cutoff using integers.
It checks the simultaneous span on all 142,068 choices of distinct
nonzero places with \(s=1,2,3\), \(k=8,16,32,64\) and \(d=2,4,14\).
As small controls below the general range it checks 11,664 two-block
weights on the complete words for \(F_5,\ldots,F_9\), with
\(A=a+2^tb,\ 0\le a\le3,\ 1\le b\le3,\ 4\le t<k\).

SHA-256 of checker and standard output, respectively

    b29e3b645b8c343043b68df0f4a8fefda9fb11acf83d4911515c4dd0e6a4bafe
    c2635841ea5a8541e939319243705e3436928265056b8346558f7f6112f3128a
