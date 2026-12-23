# A universal difference of two gains and a terminal obstruction

**PROVED with a finite rank certificate.** Use the
[two-apex alphabet](chan-pak-spliced-independent-apices.md).
Write \(H(w)\) for the count on a transitive spine with two
apices \(a\to b\), with each letter giving twice the win bit of
\(a\) plus the win bit of \(b\). For every word \(w\),
\[
 \boxed{ H(w1120)-H(w1122)=H(w1300)-H(w1302)+2. }             \tag{1}
\]
The two gains use the same single flip at the last site.
Changing from one pair to the other swaps two adjacent \(a\)-contacts.
All \(4^n\) choices in \(w=33v\), \(|v|=n\), remain available at
the ternary growth scale. Each board is strong. Both apices
reach the first site and every spine site can reach the apices
through the last sites. In 1302 and 1122 the last site reaches
\(b\), which reaches \(a\) via the first site and an \(a\)-loss.
For the lower growth bound put the first two sites respectively
in the middle and last gaps of the order \(a,b\), assign the
\(n\) sites arbitrarily to three gaps and put the first suffix site (letter 1)
in the first gap and the last suffix site (letter 0 or 2)
in the middle. All other suffix
sites can go to the final gap. The upper bound is \(2\cdot3^{n+6}\).

The empty word gives \(33-23=37-29+2\). With \(w=33\)
the gains are 140 and 138. Equation (1) concerns differences,
so it does not itself realize a prescribed count plus two.

**PROVED.** Append a terminal tournament \(D\) to the free spine,
with all spine vertices beating \(D\) and arbitrary contacts to
the two apices. Permit \(D\) empty. Compare two terminals, even
of different orders, on the same varying word. If either terminal
is transitive, a constant difference must be zero. The same holds
if both terminals beat both apices everywhere, as in the sevenfold
splice. This applies when the word varies over **just one length**
\(n\ge4\), or over words \(33v\) for just one \(|v|\ge3\).

## The twenty independent coordinates

For order \(\alpha,\beta\) of the apices set \(r=0\) for \(a,b\)
and \(r=1\) otherwise. Assign each spine site in order to a gap
before, between, or after the apices. Insist that the first site
in either of the latter two gaps is beaten by the preceding apex.
Store the numbers of assignments in coordinates \((r,m,h,p)\).
Here \(m\) records whether the first gap ends in a win against
\(\alpha\), counting empty as success. For the middle gap \(h=2\)
means empty and otherwise \(h\) is the win bit of its last
site against \(\beta\). Finally \(p\) indicates that the last
gap has begun. Start at \((r,1,2,0)\) once for each order.
For a letter with wins \(x,y\) of \(\alpha,\beta\), the choices are
\[
 (1-x,h,p),\quad (m,1-y,p)\ \text{if }h\ne2\text{ or }x=1,
 \quad (m,h,1)\ \text{if }p=1\text{ or }y=1 .
\]
These triples retain \(r\). Without an extra terminal the acceptance
bit is \(m[h=1\text{ or }(h=2,r=0)]\).

For any fixed terminal, including an arbitrary tournament, a
column \(C(r,m,h,p)\) counts completions from each state. Indeed
the terminal vertices must follow all spine vertices within each
gap, so only the recorded boundary data matter.

For a row of assignment counts write \(T_r\) for the sum in
order \(r\) at \(h=2,p=0\). Both \(T_r\) equal one.
Write \(U_r\) for the sum at \(h=2,p=1\), and \(V_r\) for
the sum at \(h\ne2,p=0\). Then \(U_r=V_{1-r}\) by moving the
single begun gap to the other position and reversing apex order.
The first-site requirement is identical. Finally the total for
each order is identical by swapping the middle and final gaps
and the two apices. These give four independent homogeneous row
relations, including \(T_0=T_1\). Let \(L\) be the resulting
20-dimensional subspace.

**FINITE-EXACT.** For the four lengths from one to four, row
ranks modulo 101 are \(4,12,19,20\) with no guard and
\(4,12,20,20\) after 33. A full rank of 20 thus gives the entire
space \(L\) over the rationals. The sum of the four letter images
of \(L\) is \(L\), by the guarded ranks at three and four, proving
the fixed-length claim at all subsequent lengths.

## Reading off the obstruction

If a difference of columns is constant on a full set of rows,
it equals a multiple of \(T_0\) on \(L\). In particular its
differences in \(m\) vanish, because the difference of two unit
rows changing only \(m\) belongs to \(L\).

Set \(d_r(h)=C(r,1,h,1)-C(r,0,h,1)\). Only completions
with no terminal site in the first gap survive. Hence
\(d_r(1)-d_r(0)=H(D)\), since the middle gap must also receive
no terminal site for this difference to survive. Here the empty
terminal counts once. Thus both tournaments must have equal
ordinary counts. If one is transitive both are. Indeed a directed
triangle would already give three paths, each extending injectively
by inserting the other sites into legal cuts.

On a transitive terminal, numbered from zero,
\[
          d_r(1)=1+\sum_{j:\ j\to\beta}2^j.
\]
Choose the last terminal site in the middle gap, with each earlier
site going to either gap. The initial one handles an empty middle
extension. The two binary readings recover *both* lists of apex
losses, up to trailing sites beaten by both apices. These trailing
sinks in succession do not change the count. This proves the first
obstruction.

In the second case, when \(D\) beats both apices,
\(d_r(1)=K_2(D)\), the count of two ordered path slots allowing
empty slots. Also \(C(r,1,1,1)=K_3(D)\). The row with one unit
at \((r,1,1,1)\) in each order belongs to \(L\) and has
\(T_0=0\), so these third counts must agree as well.
Equality of all three coordinates forces identical responses by
the [splice formula](chan-pak-spliced-independent-apices.md).

## Checking the positive identity

For the column combination \(1302+1120-1300-1122\), four
backward applications of the displayed transition give
\[
 C(0,m,h,p)=(5-p)[h=2],\qquad
 C(1,m,h,p)=(-4+[h=2])[p=0].
\]
Pairing with the row gives \(5T_0-3T_1+4U_0-4V_1=2\).
This proves (1) at every length. More generally if the initial
word is replaced by an arbitrary tournament \(P\) with arbitrary
apex contacts, all of it beating the four suffix sites, the same
argument gives \(2H(P)\). The gap assignments now specify ordered
paths within each part of \(P\), and \(T_r=H(P)\).

The [checker](../04-computation/experiments/chan_pak_two_apex_terminal_responses.py)
verifies the ranks, four columns, short cases by permutation,
a changed-letter control and the two binary readings.

    python3 -B 04-computation/experiments/chan_pak_two_apex_terminal_responses.py

**OPEN.** The terminal obstruction allows both terminals to be
nontransitive with nonuniform contacts. Edits on both sides of
the free spine are a separate question. An unrestricted exact
successor and Chan–Pak remain open here.
