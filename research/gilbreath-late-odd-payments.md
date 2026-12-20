# Late odd payments forced by one direct six

**PROVED using the cited short-interval estimates.** Consider a
sufficiently late first failure with distinct winning heights
\(6,4,3,2\), and let \(u\) be the row first reaching three.
No competing reconstruction is assumed. Write
\(A(t,i)=(D^tg)_i\) for absolute differences of the consecutive
odd-prime half-gaps, starting with prime three. As in
[three decreases](gilbreath-three-decreases.md), \(N\) is the
first failure depth and \(s\) the last earlier wall one.
Use only the terminal \(s+1\) gaps from column \(N-s\) onwards.

If \(u=D+h\) with \(D\) dyadic and \(1\le h<D\), the following
holds on either sufficiently long side of the actual four at
row \(u-1\). Put \(Q\) equal to the least dyadic integer at
least \(h\), and \(w\) equal to binary popcount. There are
even entries on this row occupying at least
\[
 \boxed{\left(\tfrac12-2^{-w(u)}-o(1)\right)2^{w(h-1)}}           \tag{1}
\]
distinct column residues modulo \(Q\), **each paying an odd
sibling somewhere from row \(h-1\) to row \(u-1\)**. This means
a payment into some row \(h,\ldots,u-1\) on its own larger-parent
path. The marked four makes no such payment. Each charged cell
has height at least four and an ancestor of height at least five
in row \(h-1\). For \(h\ge4\) every charged cell has top source
at least eight.

The result is strongest at a long trailing string of zeros in
\(h\). For instance at \(u=3D/2\), at least
\((1/8-o(1))D\) different residues are charged, and all payments
counted occur after row \(D/2-1\). At a dyadic \(u\) we obtain
a different alternative involving exact cancellations, below.

A side is sufficiently long here if the distance in columns to
the corresponding end of the cut is at least
\(N^{17/30+\epsilon}\), for any fixed small \(\epsilon>0\).
It suffices to use the first that many columns on the side.
At least one side qualifies, since \(s=N^{1-o(1)}\) and
\(\log\log N\ll u\ll N^{21/40}\). The result also holds with
\(7/12+\epsilon\) using the alternative prime input below.

## Why the actual prime labels matter

The [prime runs argument](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-PRIME-RUNS.md)
uses a constant earlier row under an even winner to restart
binary inversion. Here the earlier row has order as high as
\(h-1\), and we bound errors back on the **prime labels**. A
restart at that order can leave a whole unknown polynomial at
order zero. The crucial step is to control its change by the same
set of residues at every restart, including across arbitrarily
long runs. The actual direct four supplies the initial constant.

Use an arbitrary binary word \(f_0,\ldots,f_m\), \(m\ge v\),
whose first \(v+1\) bits have a common value \(c\). Let
\[
 v=D+h,\quad 1\le h<D,\quad D\text{ dyadic},\qquad
 b=\Delta^h f,\quad y=\Delta^v f=\Delta^D b,\quad\Delta=1+S
\]
with \(S\) forward shift over \(\mathbf F_2\).
Call a zero at \(p\) of \(y\) a reset if
\(b_p,\ldots,b_{p+D}\) all vanish. Every other zero is
charged. Let \(E\) be the set of charged indices and \(U\)
its number of occupied residues modulo \(Q\), the least dyadic
integer at least \(h\).

**Binary bound.** For every such word,
\[
 \#\{1\le i\le m:f_i\ne c\}
 \le \frac{m}{2^{w(v)}}+
      U\left\lceil\frac mQ\right\rceil\frac{Q}{2^{w(h-1)}}.     \tag{2}
\]

### Controlling the background at successive resets

Let \(P_j(x)=\binom xj\bmod2\) for integral \(x\), using the
periodic binary submask test. Pascal gives
\(\Delta P_j=P_{j-1}\) for positive \(j\).
At a reset \(p\), the labels \(f_p,\ldots,f_{p+v}\) agree
with a global binary Newton polynomial \(W_p\) of degree
less than \(h\). Indeed the \(h\)-th differences vanish on
this whole input interval, so extend the unique polynomial
through the first \(h\) labels. It has period dividing \(Q\).
The reset at zero has \(W_0=c\).

Fix once for the entire proof the periodic exceptional set
\[
 \mathcal B=\{i:\text{some }a\in E
              \text{ has }P_{h-1}(i-a-1)=1\}.
\]
It occupies at most \(UQ/2^{w(h-1)}\) residues modulo \(Q\).
We prove that every \(W_p\) agrees with \(c\) off this single
set.

Take consecutive resets \(p,q=p+L+1\), and put
\(E_0=\{e:0\le e<L,\ p+1+e\in E\}\).
At \(i=p+1+t\), for \(0\le t<L+v\), inversion gives
\[
 f_i=W_p(i)\oplus P_v(t)\oplus
       \bigoplus_{e\in E_0,\ e<t}P_{v-1}(t-1-e).                 \tag{3}
\]
The first \(v\) bits agree with \(W_p\).
The \(v\)-th difference of \(P_v\) is one, and the truncated
pulse that is zero through \(e\) and then \(P_{v-1}(t-1-e)\)
has \(v\)-th difference a single one at \(e\). This follows by
differencing down to a step and then a singleton.
All correction pulses vanish off \(\mathcal B\) since
\(v-1=D+(h-1)\). The same formula works for the final tail
without a next reset, taking all later charges.

It remains to remove the base term \(P_v(t)\) when passing
to \(W_q\). For each residue modulo \(D\), the number of
**ones** among \(y_{p+1},\ldots,y_{q-1}\) in that residue
is even. Indeed \(y_i=b_i\oplus b_{i+D}\) telescopes there.
The first and last exposed \(b\)'s vanish by the two resets.
Thus the parity of the count of \(E_0\) in each residue equals
that of the whole interval \([0,L)\).

Let \(L_0\) be a nearest multiple of \(2D\) to \(L\). The
indices \(e\) between \(L\) and \(L_0\), including the lesser
endpoint and excluding the greater, lie in distinct residues
modulo \(D\) since \(|L-L_0|\le D\). Each has a representative
in \(E_0\) modulo \(D\) by the parity equality. For
\(0\le j<D\), telescope the difference
\[
 P_v(L+j)\oplus P_v(L_0+j)=
    \bigoplus_{\min(L,L_0)\le e<\max(L,L_0)}
                        P_{v-1}(L+j-1-e).                       \tag{4}
\]
Indeed Pascal telescopes the right hand side to
\(P_v(j)\oplus P_v(L+j-L_0)\), equal to the left hand side by
periodicity. This includes negative arguments when \(L_0>L\).
The second term on the left vanishes by period \(2D\).
Each term on the right requires \(P_{h-1}(L+j-1-e)=1\), and
the congruent charge puts \(i=q+j\) in \(\mathcal B\).
Consequently (3) gives \(W_q=W_p\) off \(\mathcal B\) on
\(D\) successive labels, hence everywhere by periodicity.

Finally partition \(1,\ldots,m\) into intervals after each reset,
including the next reset if present. Off \(\mathcal B\), (3)
leaves only an initial segment of \(P_v\) on each interval.
Every length-\(n\) prefix of this mask has at most
\(n/2^{w(v)}\) ones. In each period, setting the required bits
of a uniform index gives a uniform index on the support and
never decreases it. Adding these bounds and the cost of
\(\mathcal B\) proves (2).

## From the marked four to a paid path

Take \(f_i=(p_i-1)/2\bmod2\) on the consecutive odd prime
vertices of the chosen side, including the whole supporting core
of the marked four. Read toward that side from the opposite
edge of the core, reflecting the prime list for the left side.
The [direct core](gilbreath-six-collatz.md#what-is-forced)
has all \(u\) gaps two modulo four, so the initial \(u+1\)
labels are constant. The proof applies simultaneously at
**every non-dyadic \(v\le u\)**. Now \(y\) reads the parities
of row \(v-1\), while \(b\) reads those of row \(h-1\).

At a charged site the row-\((h-1)\) input contains an odd entry
whereas the output is even. Along any larger-parent path back
to that row there must be an odd payment. Indeed if every
payment were even, so would be the retained entry in row
\(h-1\). Each extension by one site would then use an even
sibling through folds against even values and force the new
extreme even too. Conversely if every input is even then so
is every payment. This argument includes a zero output and
either choice at a tie, as in the
[route gcd identity](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ROUTE-GCD.md).
For clarity, a payment into row \(j\) is the smaller of the
two values in row \(j-1\).

On a fixed side use \(m\) of order \(N^{17/30+\epsilon}\),
choosing the side long enough for the given number of columns.
On these vertices the two sign counts are each
\((1/2+o(1))m\) uniformly. Here is the precise prime input.
Use [the short-interval estimate (1), case \(v=1\)](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ARITHMETIC-TURNS.md)
at fixed moduli one and four with smaller slack. This estimate
uses a cited zero-density preprint. At prime size \(X\) the test
windows have length \(O(X^{17/30+\epsilon/2})\), decreasing the
slack further if necessary. Partition the prime span in dyadic
size bands and then into whole test windows, discarding the
remainders. The total number of integers in all remainders is
\(O((N\log N)^{17/30+\epsilon/2})=o(m)\).
All prime values below \(\sqrt N\) can also be discarded.
On the remaining whole windows the relative errors tend
uniformly to zero. The same argument works at side exponent
\(7/12+\epsilon\) by
[the growing-depth sieve input (1)](gilbreath-growing-depth-local-gcd.md),
using the fixed small modulus four. The possible exceptional
conductor there has largest prime factor exceeding two eventually,
since a primitive real character of two-power conductor has
conductor at most eight and its zeros stay away from one on
the real axis. Equivalently one may use
[the long-interval progression estimate](gilbreath-rough-affine-obstruction.md#a-common-missing-class-across-the-whole-group)
on the full longer side only, which has \(N^{1-o(1)}\) vertices.

Since \(Q\le u=o(m)\), (2) proves (1) with \(v\) in place
of \(u\), uniformly over all those rows. At \(v=u\) every
terminal integer is one modulo three. Each even site is thus
at least four. An odd payment costs at least one on its own
winner, so the ancestor in row \(h-1\) is at least five.
If \(h\ge4\) and the source were at most seven, its height
would be at most four by row three by the
[small-source argument](gilbreath-terminal-parity-spread.md#what-the-actual-larger-parents-reconstruct).
A six or seven cannot start among the first few gaps through
prime five, so the small-prime exceptions do not change this
conclusion. This proves the source bound.

## The dyadic case and an entire band of earlier rows

At dyadic \(u\) take \(v=u-1\), so \(D=u/2\) and
\(h=D-1\). Row \(u-2\) then has at least
\((1/8-o(1))u\) distinct residues with a charge into rows
\(u/2-1,\ldots,u-2\). Here the output can vanish. A paid
zero accounts for an exact cancellation somewhere on the path,
and the lower bound of four no longer follows.

There is a useful local distinction. For such a charged position
\(i\) on row \(u-2\), both neighboring outputs at starts
\(i-1,i\) in row \(u-1\), when present, inherit the odd input
in row \(u/2-2\). If either output is even, its own winner
therefore pays oddly into a row at least \(u/2-1\) and has
source at least eight for large \(u\). If both are odd,
the even entry is flanked in row \(u-2\) by two odd entries.
The two outgoing edges are odd instead of producing a charged
even terminal entry. This alternative is retained.

More generally let \(T\) be the largest dyadic integer at most
\(u\). Apply the result at \(v=T/2+h\) for
\(T/4<h<T/2\). Summing the charges counted by **cell**,
there are \(\gg u^{\log_2 3}\) distinct even cells with an
odd payment into some row after \(u/8\). Indeed the sum of
\(2^{w(h-1)}\) in that band is
\(2\cdot3^{\log_2(T/4)}-T/2\).
Different cells can reuse the same payment or the same source.

### A stronger dyadic alternative using actual changes of prime class

Take the full longer side and \(u=2^d\), \(D=u/2\). Either
an even entry of row \(u-1\) there pays oddly into some row
from \(D\) through \(u-1\), or **every change of prime class
modulo four is isolated by at least \(u\) ranks from the next**.
In the second alternative there are at least
\[
 u N^{19/40-o(1)}\quad\text{charged cells on row }u-2,
 \qquad u^2 N^{19/40-o(1)}
       \quad\text{on rows }D,\ldots,u-2\text{ combined}.         \tag{6}
\]
These charges are into rows at least \(D\). They may include
paid zeros. In the first alternative the positive terminal
cell has source at least eight.

To prove this assume the first alternative fails. Write
\(b=\Delta^D f\) and \(y=\Delta^u f\) in the anchored coordinates.
Every zero of \(y\) has \(b=0\) on its whole interval of
\(D+1\) inputs. At consecutive zeros \(p,q=p+L+1\) the recurrence
\(b_{i+D}=1+b_i\) between them, over \(\mathbf F_2\), begins
with \(D\) zeros and alternates blocks of \(D\) zeros and
\(D\) ones. Since \(b_q,\ldots,b_{q+D-1}\) are zero, \(u\mid L\).
Starting from the initial \(u+1\) identical prime labels, the
recurrence \(f_{i+u}=1+f_i\) over the same intervening sites
alternates blocks of \(u\) equal bits beginning at \(p+1\).
At the next zero \(f_q,\ldots,f_{q+u-1}\) are constant and
\(f_{q+u}=f_q\). The induction restarts even if the constant
has flipped. The last incomplete stretch obeys the same recurrence.
This proves the separation.

The longer side has \(N^{1-o(1)}\) vertices. Every constant
run of labels has length \(O(N^{21/40})\) by
[the fixed-depth lemma at depth zero](gilbreath-three-decreases.md#application-to-the-path)
applied to even half-gaps. Indeed if its last prime is \(Z\)
then its span is \(O(Z^{21/40})\), giving
\(O(Z^{21/40}/\log Z)\) vertices by Brun–Titchmarsh.
Thus there are at least \(N^{19/40-o(1)}\) changes even after
discarding changes within \(u\) of an endpoint, which costs at most
four by separation.

Each change is a single odd top gap. On row \(D\le t<u\) the
\(t+1\) cells supported over that gap have no other odd gap
in their inputs. Exactly \(2^{w(t)}\) are odd by Rule 90.
Every remaining cell has an odd input in row \(D-1\), since
one can take a subwindow of \(D\) gaps containing this gap,
and every binomial coefficient of order \(D-1\) is odd.
It therefore pays oddly. These cell sets are disjoint for
different changes. At \(t=u-2\) each change gives \(u/2-1\)
charges, and the total per change is
\[
     \sum_{t=D}^{u-1}(t+1-2^{w(t)})
        = (3u^2+2u)/8-2\cdot3^{d-1}.
\]
The last row contributes zero. This proves (6).

**Boundary.** For dyadic \(v\), the balanced word
\(0^{v+1}1^{v+1}\) has \(\Delta^v f=0,1^v,0\) and the two
zero outputs both have constant input. Thus balance alone
cannot force a charge directly there. For non-dyadic \(v\),
taking an initial zero followed by one full period of \(P_v\)
attains the uncharged fraction in (2). The argument does not
force a second payment on the original marked four. The
additional paid paths need not reach the eventual wall.

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/gilbreath_late_odd_payments.py`.
The [checker](../04-computation/experiments/gilbreath_late_odd_payments.py)
tests all 48,110 anchored binary words and non-dyadic orders
through length eighteen with the anchor zero, which suffices
by complementation. There are 47,207 cases with charges,
including 17,152 where a reset follows a charge. It checks
the common exceptional set pointwise and the count (2).
Among all 4,096 length-six words on \(0,1,2,3\), exactly
1,768 have a charged zero apex and 216 a charged positive
even apex. It checks all tie choices and the two boundary
examples separately.
The dyadic test checks all 41,470 anchored words for
\(u=2,4,8,16\) through length seventeen. It verifies separation
in the 2,874 cases without a terminal charge and checks the
exact count in (6) for two impulses at the sharp spacing.
