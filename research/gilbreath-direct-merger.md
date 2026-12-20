# Two direct sixes meeting one step after entry

**PROVED.** Use the [prime entrance setup](gilbreath-prime-entrance-tests.md).
The actual first-failure candidate and a competing reconstruction have
the same ordered bins, different signs and the same date \(u\ge5\)
of first reaching three. Both open directly \(6\to4\), stay at four
through row \(u-1\), then stay at three through the common terminal
apex in row \(s\). The competing list consists of increasing integers
of the form \(6b_i\pm1\), without a primality assumption.
Consider the earliest possible agreement of their winning paths,
including all their directions up to the apex.

* At **any merger date**, distinct reconstructions require the two
  four-core starts to be at least two positions apart. Thus
  agreement from row \(u\) is impossible. For agreement from
  \(u+1\), fixing the placement leaves at most **two** possible
  words of changed signs, complementary on the entire terminal list.
  Only one is possible for a rival avoiding small prime divisors
  through a growing cutoff.
* For agreement from row \(u+1\), the two cores have a common
  integer extension whose row \(u-2\)
  is exactly \((4,0,0,4)\) or \((0,4,4,0)\).
* For the surviving choice at \(u+1\), the actual strip must pass a
  repeated **integer** test. Two separate chains of endpoint folds
  must produce either the same signed unit change or an exact swap
  of the final parents at height one. Each site passing this test
  has two neighbors where the two reconstructions differ by odd
  multiples of three.

The last test is evaluated from the actual primes at prescribed
positions. It need not construct the rival triangle. Failure at
one position rules out this merger. The argument does not force
a merger or prove that one of the tests always fails.

## Why the first disagreement has no spare position

Write \(p_i=6b_i-1+2z_i\) for the \(M=s+2\) actual terminal
vertices, \(p'_i\) for the other list with signs \(z'_i\), and
\(\delta_i=z_i\oplus z'_i\). Use half-gaps \(g,g'\), adjacent
absolute differences \(D\), and \(y=D^{u-1}g\), \(y'=D^{u-1}g'\).
Both rows equal one modulo three throughout by
[the strip argument](gilbreath-six-collatz.md#what-is-forced).
Both marked fours have cores of \(u\) gaps equal to two modulo
four. In the intersection of the cores the actual gaps are
**identical** in both lists, since their differences have
absolute value at most two. Thus \(\delta\) is constant on
the shared vertices.

**At any merger date the core starts differ by at least two.**
With identical starts the same gaps determine the same signs
because the pair includes a two, which forces a sign change.
Agreement on \(u\) consecutive signs propagates in both directions
by [the one-sign decoder](gilbreath-six-collatz.md#one-new-sign-or-rejection).
If the starts differ by one, consider the four in the list with
the earlier core. The corresponding reading in the second list
differs by at most two because only the first gap can differ
and each fold is nonexpanding. Both readings are one modulo
three, so they must be equal to four. Let \(x\) be the possibly
different first gap of this window in the second list. The other
\(u-1\) gaps are two modulo four, so the first fold has residue
\(\pm(x-2)\) modulo four. Every subsequent fold compares against
a multiple of four and preserves this residue up to sign. The
output four forces \(x\equiv2\pmod4\). Its distance at most two
from the original gap now forces equality of the gaps. Once again
the entire core agrees, so the gap two pins the signs and the
decoder forces identical lists. This used no bound on the date
of agreement. In particular agreement from row \(u\) is impossible
since its two parents are adjacent.

For agreement from \(u+1\), the three in the first list and the
three in the second occupy the two opposite parent positions.
Translate the common row-\((u+1)\) cell to column zero and use
the unprimed list for the left three, reflecting indices if needed.
The row-\(u\) pairs are \((3,0)\) and \((0,3)\), respectively.
Thus the possible first triples on \(y\) are
\((4,1,1)\) or \((1,4,4)\), and on \(y'\) they are
\((1,1,4)\) or \((4,4,1)\).
The only possible marked four positions at distance at least two
are zero and two and the triples are
\[
                         (4,1,1),\qquad(1,1,4).                  \tag{1}
\]

## An integral constraint on the stitched gaps

Take \(h\) on the \(u+2\) gaps of this cone, using \(g\) on the
first \(u\) and \(g'\) on the last \(u\). The definitions agree
where they overlap. The central \(u\)-gap window of \(h\) differs
from the corresponding window of \(g\) only at its last gap,
by at most two. Its reading is therefore within two of one by
(1). As a positive-depth difference of gaps all equal to two
modulo four it must be zero. Thus \(D^{u-1}h=(4,0,4)\).
At both fours the parents are four and zero, since both marked
paths stayed freely at four. The inner two parents are equal.
This proves
\[
                  D^{u-2}h=(4,0,0,4)\quad\text{or}\quad(0,4,4,0).
\]
In particular this test uses the free four on the **actual**
winner, beyond the information in (1).

## Recovering the flip word and testing actual folds

Write \(c\) for the common value of \(\delta\) on local vertex
indices \(2,\ldots,u\). With \(e=[u\text{ even}]\), the local
word of \(u+3\) bits satisfies
\[
               \delta\oplus c=(e,1,0^{u-1},1,e).               \tag{2}
\]
Indeed with \(\Delta=1+S\) over \(\mathbf F_2\), (1) gives
\(\Delta^u\delta=(1,0,1)\). At index one the two new extreme
bits of \(\delta\oplus c\) must agree. They are both one.
Indeed, the central window of the stitched gaps has
reading zero, while its actual reading in each list is one.
The differing extreme gap must change by an odd amount, so the
corresponding incident signs have unequal flip bits. This argument
works also for \(c=1\). At either outer index the only remaining
coefficient besides the outermost one is \(u\bmod2\). This gives (2).

The [late path identity](gilbreath-prime-entrance-tests.md#the-long-period-from-agreement-of-the-paths)
gives \(\Delta^{u+2}\delta=0\) on the full terminal list.
Starting from (2), extend in either direction by solving one
linear equation per new bit. The two choices of \(c\) yield
complements. If \(P\) is the least power of two at least \(u+2\),
the full word has period \(P\). Also \(\Delta^u\delta\) alternates
throughout, so \(y_i-y'_i\) is an odd multiple of three at every
other site.

For a genuine prime list, if the rival has no prime divisor
through \(Z\to\infty\), \(Z\le X^{1/100}\) for final prime \(X\),
then **\(c=0\)** eventually. In fact \(c=1\) would occupy
\(u-1\) different residues modulo \(P<2(u+2)\). They repeat
throughout \(M\gg P\), changing a positive proportion of the
actual primes by two. The [two-neighbor sieve](gilbreath-prime-entrance-tests.md#the-prime-cost-of-changing-a-sign)
bounds this number by \(O(M/\log Z)\). Here \(M/P\to\infty\)
follows from the entrance bounds in that note.

Now at every copy of (2) with the whole local cone in range,
use the \(u\)-gap window starting one site into the copy.
Only its first and last vertices change. For the actual half-gaps
of this window let \(A,B\) be its two row-\((u-2)\) readings.
Each changed endpoint prime is determined individually by
flipping its sign in the same bin. Compute the new left reading
\(A+l\) by propagating just the first change up its outer edge,
and \(B+r\) similarly for the last. At each fold with center
\(b\) an incoming change \(a\in\{1,-1\}\) at value \(v\)
produces \(|v+a-b|-|v-b|\in\{1,-1\}\), including ties.
Thus \(l,r=\pm1\).

The new apex is one modulo three **if and only if**
\[
          l=r\qquad\text{or}\qquad (A+l,B+r)=(B,A).             \tag{3}
\]
Indeed the absolute difference of the two apices is at most two,
so acceptance requires equality. Squaring gives exactly (3).
The swap requires \(|A-B|=1\). At all accepted positions the
integer readings agree, while the two immediately neighboring
readings differ by odd multiples of three by the alternating
parity identity. There are \(\gg M/u\) such tests with disjoint
central windows because the copies are \(P\) apart.

## Controls

**FINITE-EXACT.** The pair at \(u=5\)
\[
             (10,6,6,2,6,7,9),\qquad (9,7,6,2,6,6,10)
\]
has the two direct paths, common bins up to translation, and
passes the joint wheel. Thus the first merger cannot be
excluded by these local conditions alone.

Run `python3 -B 04-computation/experiments/gilbreath_direct_merger.py`.
The [checker](../04-computation/experiments/gilbreath_direct_merger.py)
tests (3) for \(0\le A,B\le24\), both unit changes where the
new parents remain nonnegative, and actual reading one modulo
three. There are 416 parallel moves, 48 swaps and 368 rejections.
It also exhausts the two direct openings in the orientation of
(1) with each separate word wheel admissible, by
[back-substitution of all skipped folds](gilbreath-prime-entrance-tests.md#controls-and-the-remaining-implication).
At the two final steps the left core adds gaps on the right with
sibling targets one then zero. The other words are their reversals.
At each retained core the checker also perturbs its first gap by
each nonzero amount of absolute value at most two preserving positivity.
None of these single-end changes retains the strip residue.
The comparison joins by bin steps, retaining different signs.
The joint wheel tests simultaneous avoidance by one translation,
using primes through 23 since there are at most 24 vertices.
These are necessary tests for prime realizations.

| \(u\) | Left cores | Left words | Pairs | Joint wheel |
|---:|---:|---:|---:|---:|
| 5 | 6 | 64 | 1 | 1 |
| 6 | 14 | 179 | 0 | 0 |
| 7 | 40 | 1,043 | 4 | 4 |
| 8 | 134 | 5,878 | 0 | 0 |
| 9 | 596 | 47,348 | 31 | 25 |

Both possibilities for the stitched integer row occur already
at \(u=9\). No all-depth exclusion follows from the two zero
counts in this table.
