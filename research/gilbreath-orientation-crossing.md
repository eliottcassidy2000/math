# Eight recursive rows force a power gap between surviving endpoints

**PROVED using the linked prime timing theorems.** There is a test
of the direct \(6\to4\to3\to2\) branch using at most eight selected
integer rows, the top half-gaps modulo 4 and the Rule 90 wall bits.
For any two sufficiently late surviving indices \(n<m\),
\[
                              m>n^{173}.
\]
With \(k\) tests the exponent can be any fixed number below
\((40/21)^k\). With recursion to termination there is at most **one**
surviving endpoint on the whole sequence. This takes \(O(\log\log m)\)
selected rows through endpoint \(m\). Producing such a row from scratch
still costs intermediate differences.

This strengthens the [near-doubling test](gilbreath-orientation-record.md)
by looking for earlier obstructions of different lengths. The stronger
bounds refer to the new list. One crossing anywhere certifies that some
wall value is nonbinary. A single surviving endpoint cannot be
dismissed by comparing it to a hypothetical second one. Its
exclusion on the actual primes remains **OPEN**.

## One observation that persists through several scales

Let \(q_0=3,q_1=5,\ldots\), \(g_i=(q_{i+1}-q_i)/2\) and
\(D x_i=|x_{i+1}-x_i|\). Put \(W_n=(D^n g)_0\), \(w_n=W_n\bmod 2\).
Rule 90 gives \(w_n=\bigoplus_{j\subseteq n}(g_j\bmod2)\) by binary
submask inclusion. For every \(n\) let
\[
 s(n)=\max\{j\le n:w_j=1\},\quad a(n)=n-s(n),\quad
 R(n)=\min\{s(n),L(n)\},
\]
where \(L(n)\) is the longest contiguous run of \(2\bmod4\) in
\(g_0,\ldots,g_n\). Both \(s\) and \(R\) are nondecreasing.

In row \(r\) let \(b_r(n)\) be the last site \(i\le n-r\)
where \(3\nmid(D^r g)_i\), with value \(-1\) for none.
For \(2\le r\le s(n)\) call \(n\) a crossing at row \(r\) if
\[
                   w_n=0,\qquad b_r(n)<a(n).
\]
Denote the first such \(n\) by \(\tau_r\), or infinity if absent.
In a finite prefix comparisons through its endpoint use only that
prefix. A running last index computes this test from one row.

* A crossing at \(n\) persists at every row \(r\le h\le s(n)\).
  All entries from \(a(n)\) through \(n-r\) are multiples of 3, so
  their differences are too. In particular \(3\mid (D^{s(n)}g)_{a(n)}\).
* If all \(W_i\) through \(n\) were binary, then \(W_{s(n)}=1\)
  followed by \(a(n)\) zeros would force row \(s(n)\) to start
  with \(a(n)+1\) ones. Indeed, the first \(a(n)\) entries in row
  \(s(n)+1\) are zero by successive use of two consecutive left
  zeros. This contradicts divisibility. Thus a crossing proves
  **some** failure by \(n\), without testing the integer wall there.
* At a first failure of the direct type the [height-four core and
  height-three strip](gilbreath-six-collatz.md#what-is-forced) give
  \(w_n=0\), \(2\le u\le R(n)\), and a crossing at \(u\).
  Therefore \(\tau_h=n\) simultaneously for **all**
  \(u\le h\le s(n)\), and \(\tau_h\ge n\) for every other row.

The [Collatz parity coding](gilbreath-six-collatz.md#the-collatz-analogy-made-exact)
chooses one orientation lift or rejects it. The new test forgets the
seed, retaining a necessary consequence of *every* lift on the actual
prime bins. It therefore tests all possible entrances without searching
a tree of Collatz trajectories. No descent property of Collatz is used.

## Recursive choice of the rows

For endpoint \(m\) set \(T_0=m\). At step \(i\ge1\), take
\[
 r_i=R(T_{i-1}),\qquad
 T_i=\min\{j\ge r_i:w_j=1\}-1 .
\]
Stop before computing \(T_i\) if \(r_i<2\). Otherwise the indicated
one exists by \(r_i\le s(T_{i-1})\). Moreover
\(s(T_i)<r_i\), so the selected rows strictly decrease. Require
\(w_m=0,\ r_1\ge2,\ \tau_{r_1}=m\), then require
\(\tau_{r_i}\ge m\) at every further selected row through step \(k\)
or termination. The previous paragraph proves necessity.

Suppose \(n<m\) both survive. In fact it suffices that \(n\) passed
its first test. Inductively \(n\le T_{i-1}\). If \(n>T_i\) then
\[
              R(n)\le R(T_{i-1})=r_i\le s(n).
\]
The crossing of \(n\) at \(R(n)\) persists to \(r_i\), so
\(\tau_{r_i}\le n<m\), a contradiction. Hence \(n\le T_i\).
If recursion terminates, the remaining prefix has \(R<2\)
everywhere, so no such \(n\) exists. These implications are exact for
every positive integer word with \(g_0=1\).

On primes use the [longest-core estimate](gilbreath-rule30-eight-orientations.md#an-executable-cutoff-from-the-actual-gaps)
\(R(T)\ll T^\alpha(\log T)^{\alpha-1}\), \(\alpha=21/40\), and
the [anchored Rule 90 mismatch](gilbreath-growing-depth-local-gcd.md#4-the-last-two-positive-payments-on-a-first-failure-path)
\(s(t)\gg_\epsilon t^{1-\epsilon}\) for every fixed \(\epsilon>0\).
The latter uses only the bits, so applies at \(t=T_i\) even in
the absence of integer safety. Since \(s(T_i)<r_i\), for any
\(\theta>\alpha\) with \(\theta<1\), every sufficiently large input
\(T_{i-1}\) gives \(T_i\le T_{i-1}^{\theta}\). Choose \(\epsilon\)
with \(\alpha/(1-\epsilon)<\theta\). For fixed \(k\) and sufficiently
large \(n\) we get \(n\le m^{\theta^k}\). Taking \(\theta\) sufficiently
close to \(\alpha\) proves the asserted exponent since
\((40/21)^8=173.2708\ldots\). In particular for fixed \(k\)
the count through \(X\) is \(O_k(\log\log X)\). For full recursion
the power contraction takes \(O(\log\log m)\) iterations to reach
bounded size, after which only boundedly many remain.

## One cell can exclude an entire interval

Here is a different way of shrinking a prefix. For \(0\le n<H\)
let \(A\) be the maximum of \(a(n)\) and put \(R=L(H-1)\).
If \(R<2\) the direct core is impossible. Otherwise find *one* cell
\[
                  i\ge A,\quad i+R<H,\quad 3\nmid(D^R g)_i .
\]
Every \(i+R\le n<H\) is excluded. Indeed \(s(n)\ge n-A\ge R\),
\(u\le R\), and this cell belongs to the strip required to vanish
modulo 3. Recurse on length \(i+R\). No earlier-failure assumption
or density estimate is needed to select the cell. If none exists
the shortcut is inconclusive.

**FINITE-EXACT.** The first \(2^{30}\) half-gaps go through prime
24,563,311,387. The wall has 536,867,328 ones. Its longest zero run
first ends at index 932,350,946. The certificate besides the two
running maxima takes just two integer cells.

| Prefix length \(H\) | \(A\) | \(R\) | \(i\) | \((D^R g)_i\) | Remaining length |
|---:|---:|---:|---:|---:|---:|
| 1,073,741,824 | 29 | 16 | 30 | 1 | 46 |
| 46 | 6 | 2 | 6 | 1 | 8 |
| 8 | 1 | 1 | — | — | 0 |

This proves the finite exclusion of the direct branch. The [existing
wider grid](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-STRIDE-FOUR.md)
already excludes sources below eight through prime endpoint \(10^{16}\).
The point of the replay is the small number of integer observations.

## Replay and hostile tests

The [C++ checker](../04-computation/experiments/gilbreath_eight_orientation_crossing.cpp)
sieves odd integers in segments, checks that the square-root sieve
covers the entire range, computes the subset XOR in packed bits and
compares its first 4096 values to the integer triangle. The [Python
checker](../04-computation/experiments/gilbreath_eight_orientation_crossing.py)
independently checks the two cones with trial division. Its exhaustive
universe is all \(4^9\) ten-gap words starting with 1 followed by entries
from \(\{1,2,5,6\}\). Of 73,198 one-probe hits counted over words,
69,273 survive full recursion. All 14,221 instances satisfying the
first-failure and crossing hypotheses survive. The word
\(1,1,1,2,2,2,6,2,6,6\) gives one-probe hits at 6 and 9.
For endpoint 9 the test at row 7 passes, and row 4 detects the
earlier crossing at 6. These are integer controls.

~~~sh
d=$(mktemp -d)
c++ -std=c++17 -O3 -march=native 04-computation/experiments/gilbreath_eight_orientation_crossing.cpp -o "$d/cross"
"$d/cross" 30
python3 04-computation/experiments/gilbreath_eight_orientation_crossing.py
python3 -O 04-computation/experiments/gilbreath_eight_orientation_crossing.py
~~~
