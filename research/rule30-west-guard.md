# A sharp eastern width and the cost of a free phase in Rule 30

**PROVED with FINITE-EXACT controls.** Write
\(x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1))\),
\(c_t=x_t(0)\) and \(e_t=x_t(1)\). In a width-\(h\) strip impose the
update for all \(j\le h\) and allow an arbitrary input at \(h+1\).
Consider a center tail starting at time \(T\) made of copies of the
[rank barrier](rule30-rank-barrier.md) block
\[
                 D=0^9\,1^{47}\,00111101.
\]
The following results concern **this driver**.

* With twelve eastern sites, from the second block on all white
  center dates have fixed neighbor bits except for phase 8. Write
  \(z_n=e_{T+64n+8}\), numbering blocks and phases from zero.
  Arbitrary \(z\) are possible with a suitable western row.
* For an update at site 13 call it an error if **neither** value at
  site 14 can give the prescribed next bit at site 13. During block
  \(n\ge1\), including the update into the next block, there must be
  at least
  \[
                          z_{n+1}(4+z_n)                         \tag{1}
  \]
  errors. This bound is simultaneously sharp for every sequence.
* With thirteen eastern sites the visible observation
  \(W_t=(c_t,(1-c_t)e_t)\) must therefore repeat. The driver is
  impossible for any initial row with a leftmost black cell.
  In particular the width-twelve constructions cannot extend through
  one more site while keeping a leftmost black cell.
* With twelve eastern sites, a hypothetical solution starting with a
  black center and zero west needs at least
  \(4\log_2 N-O_T(1)\) errors in its first \(N\) blocks. Existence of
  such a solution even with an unrestricted input at site 13 is **OPEN**
  here. The west in the sharpness construction is unrestricted.

The [sliding shield](rule30-sliding-shield.md) already excludes this
periodic driver on the infinite line. The question here is how many
eastern updates that conclusion needs, and which updates were lost
in the earlier free-input example.

## The finite shield

A driver held black for nine updates forces the next two eastern
sites to \(01\) when the next five sites obey Rule 30. This follows
from the [five-site calculation](rule30-balance-transport.md) and is
rechecked below. The pair persists while the driver stays black.
Applying this successively, \(d+3\) honest sites force an alternating
prefix \((01)^{d/2}\) after \(9d/2\) black updates for even \(d\ge2\).

During the next \(d\) ticks, even if the center changes, the initial
black bit at site \(d\) stays black through relative date \(d-1\).
Indeed the stripe remains unchanged on sites \(t+1,\ldots,d\)
at relative time \(0\le t<d\) by induction, since a black final
site masks the next input. Thus the first \(d\) sites evolve
independently of the exterior for these \(d\) updates. There is a
unique length-\(d\) center word \(w_d\) that leaves these sites zero.
Solve for the final bit at site \(d\) first and proceed west, since the
driver at tick \(i\) enters final site \(d-i\) by a single path with
XOR coefficient one, and later ticks cannot influence it.

For \(d=8\), \(w_d=00111101\). Hence every block ends with sites 1
through 8 zero at width twelve, even with arbitrary site 13.
At the next eight white dates the neighbor is zero. At phase 8
it equals site 9 at the start of that block by propagation through
zeros. The three white dates in the final steering word read
\(0,1,0\), by evolving from the alternating stripe. This proves the
claimed form of \(W\).

More generally, for a repeated word
\(0^{d+1}1^R w_d\) with \(R\ge9(d/2+1)\), width \(d+5\) suffices to
force \(W\) periodic after one block. The extra pair \(01\) at sites
\(d+1,d+2\) persists through the steering word because site \(d\)
drives it black for all \(d\) ticks. Thus the next block starts even
with site \(d+1\) zero. In particular this applies to \(D\).

## Counting the missing updates

Store sites 1 through 13 in an integer \(s\), nearest in the low bit.
At a given center bit \(c\) update the first twelve sites, getting
the integer \(y\). If the present bits at 12 and 13 are \(a,r\), then
a proposed next bit \(b\) at site 13 has cost
\(r[b=a]\). Indeed a white site can read either input from its east
and a black site must become \(1-a\).

Minimize total cost subject to a final black bit at site 9. Start
with \(V_{64}(s)=0\) when site 9 is black and 65 otherwise, a
penalty larger than the cost of any successful path. For
\(i=63,\ldots,0\), using \(c=D_i\), take
\[
 V_i(s)=\min_{b=0,1}\bigl(r[b=a]+V_{i+1}(y+4096b)\bigr).
\]
This exhausts all choices of input, including the first bit of the
next block. The values \(V_0(256j)\) for \(j=0,\ldots,31\) are

    5 5 4 5 7 5 4 6 4 8 4 6 7 5 4 7
    4 8 8 5 7 5 4 7 4 8 4 6 8 5 4 7

The first eight sites start zero after the initial block, so the
even and odd indices are precisely the cases \(z_n=0,1\). Their
minima prove (1).

For equality start a block with the first twelve sites
\(S(0)=\mathtt{200}_{16}\) or \(S(1)=\mathtt{100}_{16}\). Use these
64 bits at site 13, earliest in the low bit, in hexadecimal.

| Current bit | Next bit | Input | Errors |
|---:|---:|---|---:|
| 0 | 0 | `eee60c00001806e0` | 0 |
| 0 | 1 | `02222060001806e0` | 4 |
| 1 | 0 | `eeee018000000030` | 0 |
| 1 | 1 | `0222220600003006` | 5 |

Each starts with site 13 white and ends with the first twelve sites
equal to \(S\) of the next bit. The last update is checked using the
next input zero. These four paths concatenate without any extra cost.
Complete the west uniquely using
\[
              x_t(j-1)=x_{t+1}(j)\oplus(x_t(j)\lor x_t(j+1)).
\]

## What the western edge requires

If \(W\) repeats eventually, the last display forces the same
period with the same onset at all sites west of the center. This is
impossible with a leftmost black cell, which moves one site left
per tick. In particular zero errors from some time on would force
all sufficiently late \(z_n=0\), contradicting this observation.

For a black center and zero west at date zero, two identical
\(W\)-windows at dates \(a<b\) have length at most \(b\). Otherwise
the inverse recovers equal bits down to site \(-b\), reached only
at the later date. A run of \(q\ge1\) zero bits starting at block
\(n\ge1\) thus gives
\[
             64(q-1)\le T+64(n+1).
\]
There are infinitely many ones. Consecutive one indices \(i<j\)
past the first block satisfy \(j\le 2i+4+T/64\), by applying the
inequality with \(n=i+1\), or directly if they are adjacent.
The initial zero run is also bounded in terms of \(T\).
Consequently the first \(N\) blocks contain at least
\(\log_2 N-O_T(1)\) ones. Apply (1).

For fixed center and prescribed initial west the visible bits also
have no remaining freedom. Inverting successively, the bit at
\(-j\) at date zero contains \((1-c_{j-1})e_{j-1}\) with unit XOR
coefficient and otherwise only earlier visible bits and center data.
This is [the triangular identity](rule30-rank-barrier.md). The
unrestricted construction does not provide a choice of bits under
that constraint.

## The seven individual rank tests survive at width twelve

The sharpness paths can retain the properties of the earlier
[rank barrier](rule30-rank-barrier.md). Follow the true singleton
through the first 504 updates on the twelve sites. At date 504
the state is \(\mathtt{d00}_{16}\). For eight updates use center
word \(\mathtt{88}_{16}\) and site-13 word \(\mathtt{37}_{16}\)
in the same time convention, reaching \(S(1)\) at date 512.
The center first departs from the singleton at date 504, hence the
first extra black initial site to the west is \(-504\) by the
triangular identity.

Use \(z_{2i}=1-\tau_i\), where \(\tau_i\) is the parity of the binary
digit sum of \(i\), and leave odd-indexed bits arbitrary. For the
seven streams
\[
  N_t(j)=x_t(j)x_t(j+1)\quad(1\le j\le6),\qquad
  f_t=N_t(1)\oplus N_{t+1}(2),
\]
the respective phases \(8,7,6,5,4,3,6\) read \(z_n\) in all four
paths. For each stream and every nonzero shift modulo 64 there is
a phase where the two sets of possible values before and after
the shift are disjoint, even allowing independent path choices.
This finite test replaces the earlier phase-63 test.

For each stream a prefix of length \(L\) with period \(s>0\) from
\(A\) satisfies \(L\le 2A+10s\). Indeed if violated with \(L>1536\),
the periodic part from \(\max(A,512)\) has length greater than
\(L/2\). Since \(s<L/10\), all phases can be compared and the
disjointness test forces \(s=64l\). There are at least
\(\max(11,5l-1)\ge4l+2\) consecutive complete blocks. Reading
the stated phase and restricting to even blocks would give a
length-\(2l+1\) segment of the complemented Thue–Morse sequence
with period \(l\), excluded by the same elementary parity argument
as in the rank barrier. For \(L\le1536\), the checker permits each
variable output to be a fresh wildcard and scans all possible lags
through 153 backwards. The seven upper bounds on \(L-2A-10s\)
for the scanned lags are \(-7,-7,-5,-5,-3,-3,-8\).
Larger lags directly satisfy the inequality.

Finally choose the odd-indexed bits exactly as in the rank barrier.
The identical phase readings on the same cuts yield identity matrices
over the binary field and signed Walsh matrices on alternate scales,
while the whole center sign matrix has rank one on those cuts.
This leaves the question of unbounded center rank for the singleton
**OPEN**.

## Reproduction

    python3 -B 04-computation/experiments/eight_rule30_west_guard.py
    python3 -OB 04-computation/experiments/eight_rule30_west_guard.py

The [checker](../04-computation/experiments/eight_rule30_west_guard.py)
uses all 8192 states in the cost recursion. It derives legal successors
by trying both exterior bits and independently counts the errors of
the four witness paths by the local criterion. It compares scalar and
packed updates and checks the short prefix, phase readings, marker
tests and finite repeat bounds.

The SHA-256 of the recorded standard output is
`167b578fef8af2af9463cd04a832958b724f932ea8fa4d35ee189e6d756ba802`.
