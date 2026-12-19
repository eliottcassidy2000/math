# At every dyadic width many terminal phases must change parity

**PROVED using the linked prime-sign estimates.** Write \(q_i\)
for consecutive odd primes starting at 3, \(g_i=(q_{i+1}-q_i)/2\),
\(A(t,i)=(D^t g)_i\) with \(Dx_i=|x_{i+1}-x_i|\).
For **any** \(N\) let \(s<N\) be the last earlier odd wall index
(\(A(s,0)\) odd), and \(p=N-s\). Earlier safety is unnecessary.
For dyadic \(B\) define
\[
 R_t(B)=\#\{r\bmod B:\text{both parities occur among }
    A(t,p+j),\ 0\le j\le s-t,\ j\equiv r\bmod B\}.
\]
This counts phases in which **every** \(B\)-periodic prediction
must make an error. Neither a count of odd entries alone nor a
count of their occupied phases requires this.

Let \(\beta\) be the supremum of real parts of nontrivial zeros of
\(L(z,\chi_4)\), so \(1/2\le\beta\le1\). Fix \(0<\delta<1\) and
\(\epsilon>0\). Uniformly for **every sufficiently large dyadic**
\(B\le N^{1-\delta}\),
\[
 \boxed{\quad R_{B-1}(B)\ge B^{\beta-\epsilon},\qquad
 R_t(B)\ge 2^{\operatorname{popcount}(t)}B^{\beta-1-\epsilon}
                             \quad(0\le t<B).\quad}             \tag{1}
\]
This is complementary to the
[separated cones theorem](gilbreath-terminal-parity-spread.md).
A large phase count controls cardinality but does not require
the chosen cones to be disjoint.

For an even first failure on the direct \(6\to4\to3\to2\)
branch let \(u\) be the first date at three. At **every** such scale with \(B/2\ge u\), any
separate choice of a \(B\)-periodic parity word for each terminal
row \(B/2\le t<B\) incurs at least
\[
         \frac23 B^{\log_2 3+\beta-1-\epsilon}                 \tag{2}
\]
errors in total. Indeed
\(\sum_{B/2\le t<B}2^{\operatorname{popcount}(t)}
=2\cdot3^{\log_2 B-1}\). Predicting zero counts actual odd
multiples of three, hence entries of height at least three.
The exponent before the \(\epsilon\) loss is at least
\(1.08496\). This works already for the least dyadic \(B\ge2u\).
By the [entrance bounds](gilbreath-terminal-parity-spread.md)
\(u\to\infty\) and \(u\ll N^{21/40}\) for any late candidate,
so for example \(\delta=1/4\) works there. The estimate remains
valid simultaneously up the dyadic scales. No location or
orientation of the original six is used.

## The one coefficient missed at the end

Write \(f_i=(q_i-1)/2\bmod2\), \(\Delta=1+S\) for forward
shift \(S\) over \(\mathbb F_2\), and \(P_j(x)=\binom{x}{j}\bmod2\)
for every integer \(x\), using the periodic binary submask test.
As in [binary interpolation](gilbreath-terminal-parity-spread.md#binary-interpolation),
\(f\) through \(N\) extends to a binary Newton polynomial of
degree at most \(s+1\). The coefficient of order \(i+1\) is the
parity of \(A(i,0)\) for \(i<N\). The extension may differ
from the actual bit at \(N+1\) only if \(A(N,0)\) is odd.
Also \(s=N^{1-o(1)}\) by the
[prefix period argument](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-FIRST-FAILURE.md).
We use the one missing high coefficient from the
[switch mesh](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-SWITCH-MESH.md#a-missing-column-leaves-one-possible-background)
on columns of the prime labels themselves.

Write \(s+1=vB+w,\ 0\le w<B\). We may take \(v\ge3\).
For each \(0\le r<B\) set \(F_r(q)=f_{p+qB+r}\), with this
polynomial extension understood, including negative \(q\).
Its Newton degree in \(q\) is at most \(v\), by translation
and the binary factorization
\[
             P_{jB+l}(qB+r)=P_j(q)P_l(r),\quad 0\le l<B.
\]
The observed range of \(q\) in the terminal **vertices** is
\(0,\ldots,v\) for \(r\le w\) and \(0,\ldots,v-1\) otherwise.
By the Rule 90 identity \(\Delta^B=1+S^B\), the differences
\(F_r(q+1)+F_r(q)\) on this range are, except possibly at the last pair,
exactly the row-\((B-1)\)
observations in phase \(r\).

Discard the mixed phases and the phase containing \(N+1\), at
most \(R=R_{B-1}(B)+1\) phases. On every remaining
phase these differences are constant. Thus, for **all** integer
\(q\),
\[
            F_r(q)=a_r+b_rP_1(q)+c_r P_v(q),\qquad
            c_r=0\ \text{if }r\le w.                            \tag{3}
\]
Indeed a constant difference gives an affine word on the observed
range. Newton interpolation fixes all coefficients except possibly
the last on the shorter columns. This last term cannot be dropped.
For example \(f_{p+x}=P_{vB}(x)\), \(s+1=vB,\ v\ge3\), has zero
observations of the difference on every shorter column, yet those
columns are one at \(q=v\). This is an algebraic control only.

## An attained rightmost zero

Use the [prime-sign rank theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-RANK-BANDS.md)
when \(\beta\) is attained. Fix a small \(\eta>0\) so
\((1+2\eta)(1-\delta)<1\) and \(2\eta<\epsilon/2\).
There is a dyadic \(W\) between \(B^{1+\eta}\) and
\(B^{1+2\eta}\) with nine prime-sign rows of width \(W\),
in a fixed initial number of rows, at pairwise Hamming distance
at least \(cW^\beta(\log W)^{\beta-1}\). Apply the theorem with
size parameter \(B^2\) and band endpoints
\((1+\eta)/2,(1+2\eta)/2\), decreasing \(\eta\) below \(1/4\)
if necessary. These rows fit the prefix.

Put \(\lambda=W/B\). In column \(l\) of those rows the rank
\(jW+l\) has \(r=(l-p)\bmod B\) and
\[
 q=\lambda(j+h_l)+d_l,\qquad
 h_l=\lfloor(l-p)/W\rfloor,\quad 0\le d_l<\lambda .
\]
As \(l\) varies there are at most two values of \(h_l\).
Since \(\lambda\) is even, \(P_1(q)\) is fixed within a column.
Furthermore \(P_v(q)\) is a fixed bit times
\(P_{\lfloor v/\lambda\rfloor}(j+h_l)\).
By (3), after removing at most \(R\lambda\) exceptional columns
the rows have at most four distinct patterns, one per pair of
high bits. Two of the nine rows must therefore agree there.
Their separation requires
\[
       R\lambda\ge cW^\beta(\log W)^{\beta-1}.
\]
As \(W/B\le B^{2\eta}\), this gives the first bound of (1), absorbing the extra column in the exponent slack.
Enlarging the width before applying the distance estimate is
what allows **every** \(B\), even though the input gives a
selection of widths in each power band.

## Off the critical line

For \(\beta>1/2\), whether attained or not, use the
[short-window sign theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line)
with one fixed admissible exponent \(b>1\). Keep the same \(\eta\).
We find a consecutive interval of prime ranks of length
\(\gg B\Lambda\) and location \(\asymp B\Lambda\) on which (3)
is periodic on all the retained phases with a common short period.

* If \(v\) has a one-bit of value \(\Lambda\) between
  \(B^\eta\) and \(B^{2\eta}\), take ranks in
  \([4B\Lambda,8B\Lambda]\). The quotients
  \(q=\lfloor(i-p)/B\rfloor\) include a full run of
  \(\Lambda\) consecutive whole blocks on which that bit is
  zero, by its period \(2\Lambda\). There \(P_v(q)=0\) and
  period \(2B\) suffices in prime rank.
* Otherwise let \(\Lambda=\lfloor B^{3\eta/2}\rfloor\) and
  use the same rank range. The bits of \(q\) of value greater
  than \(B^{2\eta}\) are jointly constant except for at most
  one boundary, even for negative \(q\). On a subinterval of
  comparable length avoiding it, \(P_v(q)\) depends only on
  these fixed bits and bits below \(B^\eta\). A period \(B\)
  times the least dyadic integer at least \(2B^\eta\) suffices.

Both ranges fit inside the prime prefix. Set all discarded
columns to zero to give a periodic template there, of period at
most \(X^{1-\xi}\) for some fixed \(\xi>0\), where \(X\) is the
prime at the middle rank of the subinterval. Indeed
\(X\asymp B\Lambda\log(B\Lambda)\), and the two period ratios
to \(B\Lambda\) are respectively \(O(B^{-\eta})\) and
\(O(B^{-\eta/2})\). By the prime number theorem the interval
\([Xe^{-h},Xe^h]\), \(h=(\log X)^{1-b}\), has all its prime
ranks within this subinterval for large \(B\). The number of
template errors is \(O(R\Lambda)\). The sign theorem gives
\[
                    R\Lambda\gg X^{\beta-\epsilon/4}
\]
for small \(\epsilon\), proving the same bound on \(R\).
The two cases exhaust the possibilities since the supremum
\(1/2\) would be attained by the functional equation.

## Recursive transfer to individual rows

For \(0\le t<B\), the top cut in (1) is obtained from cut \(t\)
by \(\Delta^{B-1-t}\). At any phase where it takes both values,
at least one contributing earlier phase must take both values.
The offsets are exactly the binary submasks of \(B-1-t\);
there are \(B/2^{\operatorname{popcount}(t)}\) of them. Thus
\[
          R_{B-1}(B)\le (B/2^{\operatorname{popcount}(t)})R_t(B).
\]
This proves (1). The factor can be attained for every \(t\)
by a sufficiently long binary word with a single interior one
at cut \(t\), since the descendants at the later cut have distinct
residues. The word is realizable as a parity cut by solving for
the next bit successively. No prime realization is asserted.

## Three surviving subgrids out of four

There is a stronger count for a whole band. Let \(D=2^d\le B\)
with \(B\) dyadic, and take any starting row \(a\ge0\).
For every fixed integer \(K\ge1\), for all sufficiently large \(N\)
and **all** \(a+D+B\le N^{1-\delta}\),
\[
                 \sum_{t=a}^{a+D-1} R_t(B)\ \ge\ 3^d.           \tag{4}
\]
Moreover any row-by-row \(B\)-periodic prediction makes at least
\(K3^d\) errors on those terminal cuts. The factor \(K\) counts
distinct errors, which can reuse phases, so it is absent in (4).
This strengthens (2) in total mass. It does not give its
single-row precursor (1).

Here is the local binary fact. Suppose \(Y(t,i)\) evolves by
\(Y(t+1,i)=Y(t,i)+Y(t,i+1)\) and \(Y(a+D-1,i_0)=1\).
Require the rows from \(a\) through \(a+D-1\) to contain
\([i_0-2(D-1),i_0+2(D-1)]\) and the recurrence wherever used.
Then in that rectangle the ones occupy at least \(3^d\)
distinct pairs \((t,i\bmod D)\).

For \(D=1\) this is immediate. Otherwise split both coordinates
by parity, measuring time from \(a\). The four subgrids obey
the same rule since \(\Delta^2=1+S^2\). In the last row of
at least three subgrids there is a one within distance two of
\(i_0\) in original space. Indeed write \(i=i_0\) and \(x\)
for the penultimate row. The last-row one uses opposite bits
\(x_i,x_{i+1}\). If \(x_i=1\), it supplies a second subgrid,
and either \(x_{i-1}=1\) or the last row at \(i-1\) supplies
a third. If \(x_{i+1}=1\), use \(x_{i+2}\) or the last row at
\(i+1\). After rescaling
each has the required margin since
\(2+2\cdot 2(D/2-1)=2(D-1)\). The residue pairs produced in
different subgrids are distinct by parity and the pairs from
one subgrid stay distinct on doubling the coordinates.
Induction proves the assertion with this margin. A single
starting impulse, with all its descendants inside the rectangle,
attains \(3^d\) since row \(j\) has \(2^{\operatorname{popcount}(j)}\)
ones and extent at most \(D\). For instance take the last-row
one directly below the initial impulse at the same index.

Apply this fact to
\[
       Y(t,i)= A(t,i)+A(t,i+B)\pmod2
             = A(t+B,i)\pmod2 .
\]
The [prime switch mesh](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-SWITCH-MESH.md)
provides \(K+2\) odd sites in the terminal cut at row
\(a+D-1+B\), since this is the output of switches one row
earlier. Choose the exponent for the mesh strictly between
\(1-\delta\) and 1, then its width in a still higher band.
Their mutual distances exceed \(10(B+D)\) for all sufficiently
large \(N\). Discard at most one near each boundary. Each remaining
site gives a rectangle with the required margin. A one in \(Y\)
forces a mixed phase of \(A\) at that time, and distinct phases
modulo \(D\) stay distinct modulo \(B\). This proves (4).

Within one rectangle choose one pair of positions \(i,i+B\)
for each of the \(3^d\) distinct time and residue pairs.
No two selected comparisons share a cell, since \(D\mid B\).
The rectangles including their translates by \(B\) are disjoint
between the \(K\) centers. Each comparison forces a prediction
error at one of its two positions. Thus the \(K3^d\) bound holds.

For the height-six branch in particular take \(a=u,\ D=B\).
In the **first \(B\) rows starting at the entrance**, there
are at least \(K B^{\log_2 3}\) odd entries of height at least
three whenever \(u+2B\le N^{1-\delta}\). Even allowing a
different dyadic template of period dividing \(B\) at each row
costs that many errors. This uses the [integer strip](gilbreath-six-collatz.md#what-is-forced)
to supply divisibility by three. A first-failure wall is only
needed for that final application.

**OPEN.** Many observations can share a single source, and even
disjoint sources may give [one orientation](gilbreath-terminal-parity-spread.md#one-reconstruction-with-arbitrarily-many-free-threes).
The counts leave open how to force [incompatible reconstructions](gilbreath-reconstruction-separation.md)
from the integer values or how their supports meet.

## Finite controls

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/gilbreath_terminal_phase_distance.py).

    python3 -B 04-computation/experiments/gilbreath_terminal_phase_distance.py
    python3 -OB 04-computation/experiments/gilbreath_terminal_phase_distance.py

The 3,264 terminal words include every binary word at \(B=2\),
\(v=3,4\) and both remainders, plus 48 fixed-seed samples per
remainder at \((B,v)=(4,3),(8,7),(16,15)\). The tests use
independent Newton inversion, translated larger grids and exact
submask propagation. There were 199 nonzero missing coefficients.
The explicit last-coefficient examples are checked separately.

The three-subgrid test exhausts all assignments of \(5(D-1)+1\) starting bits
for \(D=1,2,4\), then takes 512 fixed-seed rows per dyadic width
through 128. It counts distinct pairs directly, with a separate
sharp impulse and an all-zero control. On actual primes at
\(N=32768\), \(s=32766\), all \(B\) phases are mixed on row
\(B-1\) at each dyadic width from 8 to 256. No general full
coverage claim is made.
