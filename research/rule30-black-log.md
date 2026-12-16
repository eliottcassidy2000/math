# A logarithmic margin for black runs at the Rule 30 center

**PROVED.** Start Rule 30 with a single black cell at the origin. If
the center is black throughout times \(a,\ldots,a+L-1\), then
\[
 \boxed{5L+9\lfloor\log_2 a\rfloor\le 3a+68\qquad(a\ge64).}
\]
More precisely, for any integer \(c\ge1\),
\[
 a\ge16\cdot4^c\quad\Longrightarrow\quad 5L+18c\le3a+23.       \tag{1}
\]
The run need not be maximal. This improves the order of the additive
margin in [the earlier black-run bound](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30WhiteSpacing.lean#L227-L241)
from double logarithmic to logarithmic. The three Rule 30 prizes remain open.

## Two inputs

Write \(x_t(i)\in\{0,1\}\) for the cell at position \(i\), with black
equal to one. In left-edge coordinates \(D_k(t)=x_t(k-t)\),
\[
 D_0(t)=1,\qquad
 D_{k+2}(t+1)=D_k(t)\oplus(D_{k+1}(t)\lor D_{k+2}(t)).           \tag{2}
\]
Write \(E_k(t)=[k-t\text{ is even}]\). This checkerboard also solves
(2) away from the boundary.

* **CITED.** [Black-run erosion, theorem black_block_back](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30BlackRunErosion.lean#L115-L136)
  says that at time \(a-s\), \(0\le s\le a\), the physical sites
  \(-L+1-s\le i\le -4s\) agree with the checkerboard. Thus at that
  time the agreement in left-edge depth holds on
  \([a-L+1-2s,a-5s]\).
* **CITED.** [White-run logarithmic margin, theorem left_driver](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30WhiteRunLogMargin.lean#L71-L90)
  gives every depth through \(6c\) period \(P=2^c\) from time
  \(H=1+6cP\). Throughout, a period need not be least.

## Extending the period through staggered checkerboard observations

Suppose the pair \(D_k,D_{k+1}\) has period \(P\) from \(h\), and
\(D_{k+1}\) is black at some time no earlier than \(h\). Then
\(D_{k+1},D_{k+2}\) has period \(P\) from \(h+P\). Indeed one of the
first \(P\) ticks from \(h\) has \(D_{k+1}=1\), so at this tick
(2) forgets the old value of \(D_{k+2}\). Comparing with the same
tick one period later gives equality of the outputs, and the common
drivers preserve equality from then on. This is the reset case of
[THM-4047, left-front affine monodromy](../01-canon/theorems/THM-4047-rule30-left-front-affine-monodromy-clock.md).
Without the black sample a reset is not guaranteed. For example the
constant drivers \(1,0\) give an alternating third column.

Set
\[
 j=6c-1,\qquad J=j+4P .
\]
Assume to the contrary that \(5L+18c\ge 3a+24\).
For **each** \(j\le k\le J\), the pair \(D_k,D_{k+1}\) agrees with
\(E_k,E_{k+1}\) throughout the consecutive times \(a-s\) for
\[
 \max\left(0,\left\lceil\frac{a-L+1-k}{2}\right\rceil\right)
     \le s\le
      \left\lfloor\frac{a-k-1}{5}\right\rfloor.                 \tag{3}
\]
Before imposing \(s\ge0\) the count is at least
\[
 \frac{5L-3a+3k-10}{10}
 \ \ge\ \frac{11+3(k-j)}{10}.
\]
This follows by reducing the upper numerator by at most four and
increasing the lower numerator by at most one. It gives at least two
times everywhere and at least \(P\) at \(J\). Clipping a negative
lower endpoint to zero leaves at least \(P\) times, because
\(a\ge J+5P-4\) by \(c\le P/2\) and \(a\ge16P^2\).

All times in (3) are at least \(4a/5\), hence later than
\[
 H+4P^2=1+6cP+4P^2\le1+7P^2<4a/5.
\]
Starting at \(j\), the cited driver bound and the reset observation
give the pair at each \(k\) period \(P\) from \(H+(k-j)P\) by
induction. In fact the two checkerboard times at \(k\) ensure a
black sample of the second column after this onset. The times in (3)
depend on depth. Requiring one common spatial interval covering
\(4P\) extra depths would lose the logarithmic improvement.

At \(J\) the pair agrees with the checkerboard for a full period
after the onset. Since \(P\) is even, it agrees forever thereafter.
Solving (2) for \(D_k(t)\) extends this agreement west by one depth
at a time, without any loss at the starting time. This forces \(D_0\)
to alternate, contradicting \(D_0=1\). This proves (1). For \(a\ge64\)
take \(c=\lfloor(\lfloor\log_2a\rfloor-4)/2\rfloor\) to get the
displayed logarithmic bound.

## What an almost extremal run would force in the octal kernel

This gives a conditional nonautomaticity test for the [recursive
eight-way split](rule30-eight-center.md). It uses arbitrarily large
windows of the actual center, with no auxiliary trace. It does not
show that such windows occur.

For a monochromatic interval \([a,b)\) of color \(e\) and length
\(L=b-a\), put \(D=ua-vb\). Use \((u,v)=(2,1)\) for white and
\((8,5)\) for black. By the [white logarithmic margin](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30WhiteRunLogMargin.lean)
and (1), a fixed \(D\) is possible at only finitely many starts
for either color.

Count the depths \(d\ge0\) with
\[
                     |D|<8^d\le\min(a,L).
\]
Let \(M\) be their number. Let \(R\) be the binary rank of all the
infinite words \((c_{8^d m+r})_{m\ge0}\), \(0\le r<8^d\), over
these depths **together**. Then
\[
                      M\le(u+v+1)2^{3(R+e)^2}.                   \tag{4}
\]
In particular, if \(L/a\) approaches 1 along white windows or
\(3/5\) along black windows with \(a\to\infty\), the octal kernel
has infinite rank. Either case excludes automaticity in base 2 or 8
and hence eventual periodicity. Conversely, a finite kernel forces a
strict proportional saving in both run bounds at all sufficiently
large starts. The existence of arbitrarily long runs alone would
exclude eventual periodicity, but would not generally exclude
automaticity.

For the proof take \(f_t=c_t\oplus e\). At scale \(w=8^d\) record
three subspaces spanned by \((f_{wm+r})_{m\ge0}\) over, respectively,
all residues, residues \(r\ge a\bmod w\), and residues \(r<b\bmod w\).
Call them \(U,S,T\). Also keep the integer
\[
             h=\frac{u(a\bmod w)-v(b\bmod w)-D}{w}.
\]
It lies in \([-v,u]\). If \(A=\lfloor a/w\rfloor\) and
\(B=\lfloor b/w\rfloor\), then \(A\ge1\), \(A<B\), and
\(uA-vB=-h\). The interval is monochromatic precisely when every
member of \(S\) vanishes at \(A\), every member of \(T\) at \(B\),
and every member of \(U\) at each intervening integer.

The next state depends only on this state and the next endpoint
digits \(i=A\bmod8,\ j=B\bmod8\). With
\((Q_kg)(m)=g(8m+k)\), its entries are
\[
 \sum_{k=0}^7 Q_k U,\quad Q_i S+\sum_{k>i}Q_k U,\quad
 Q_j T+\sum_{k<j}Q_k U,\quad (h+ui-vj)/8.
\]
Here sums are subspace sums over octal digits. If two recorded
states agreed, repeat the intervening pair of digit strings any
number of times, keeping the low digits below the first cut and
the high integers \(A,B\) above the second cut fixed. At the new
cut the four entries are identical. The same high test succeeds
and the equation \(uA-vB=-h\) retains exactly the same deficit
\(D\). Starts tend to infinity since \(A\ge1\). This contradicts
the fixed-deficit restriction. Thus all \(M\) states are distinct.
The subspaces lie in a common space of dimension at most \(R+e\).
Each can be described by a list of \(R+e\) vectors, padding a basis
with zeros. Counting descriptions proves (4).

For an automatic word, reading the high digits first leaves one of
finitely many states from which the padded low digits merely select
an output function. Thus there are finitely many residual words,
allowing a separate value at \(m=0\). Binary digits can be grouped
in threes for octal. As a hostile control, a word taking value one
exactly at powers of eight has arbitrarily long white runs and is
automatic. It does not satisfy the Rule 30 fixed-deficit restriction.

## Finite controls

The [independent check](../04-computation/experiments/eight_rule30_black_log.py)
exhausts reset drivers of periods through six, checks both endpoints
of (3) at the first five starts for each \(1\le c\le13\) and each
tested depth, and evolves signed sites through 1,024 rows. It finds
490 black center entries. These checks do not replace the proof.

    python3 04-computation/experiments/eight_rule30_black_log.py
    python3 -O 04-computation/experiments/eight_rule30_black_log.py
