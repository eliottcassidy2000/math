# Consecutive prime gaps change the 7, 21, 63 threshold calculation

**PROVED.** Let \(K>0\) count the [paid children that survive to
the last one](gilbreath-seam-survival.md) in the \(6\to4\to3\to2\)
branch of a hypothetical first Gilbreath failure. This counts the
secondary larger-parent path. It does not count all exposed odd
comparisons. Let \(u\) be the first row of the selected three.
The *other* source, strictly to the left of the winning six, has
full prime gap \(G\) satisfying

| Path to the last one | Earlier bound | On consecutive odd primes |
|---|---:|---:|
| No switch, \(u\ge2\) | \(12K+4\) | \(12K+6\) |
| Switch, \(u\ge3\) | \(12K+10\) | \(12K+12\) |

At \(u=2\) with a switch we retain \(12K+10\). The
[three-decrease theorem](gilbreath-three-decreases.md) gives
\(u\to\infty\) for late failures on this branch.

## Why one extra half-gap unit is necessary

Use half-gaps \(g_i=(q_{i+1}-q_i)/2\) from the odd primes starting
at three. At row \(t\) write \(A(t,i)\) for the \(t\)-th adjacent
absolute difference in column \(i\). In the notation of the
[ancestry proof](gilbreath-seam-survival.md#larger-parent-paths-and-the-last-switch),
let \(p=N-s\), and follow the larger parents of \(A(s,p-1)=1\).
Write \(H\) for this path's height on row \(d\), with
\[
 (d,h)=
 \begin{cases}
 (u,6K+1)&\text{without a switch},\\
 (u-1,6K+4)&\text{with a switch}.
 \end{cases}
\]
We have \(H\ge h\) and \(H\equiv1\bmod3\). In the first case
this is the backward sum \(H=1+3J+6C\), \(K=\lfloor J/2\rfloor\).
In the second, the path went through a driver at least \(6K+3\).
Its ancestor on row \(u-1\) lies in the strip congruent to one
modulo three. All raw gaps used here start at column at least
\(p-1\), and \(2^{p-1}\ge6K-2\) by the same proof. Hence
\(p\ge3\) and all these primes exceed three.

Suppose \(d\ge2\). The first step pays at least one. If the
half-gap source is \(H+1\), the first pair is \(1,H+1\) in
some order and the second step must be free. The zero neighbor
at row one requires repeating one of those two gaps. Both are
nonzero modulo three, so three consecutive prime vertices
would cover every residue modulo three. This is the
[repeated-gap test](gilbreath-three-decreases.md#application-to-the-path)
applied to the **secondary** path. Thus \(G\ge2H+4\), as claimed.
This proof uses the prime residues and the true triple of gaps.
The obstruction need not hold at depth one.

## The two endpoints of the Chan–Pak ladder

Take the [paired addresses](collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md)
\[
 M_j=7\cdot3^j,\qquad a_j=(M_j-1)/2,\quad b_j=a_j+1 .
\]
They start at \((3,4),(10,11),(31,32)\).
[THM-1370, H-spectrum omits 7 and 21](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
excludes \(M_0,M_1\) as tournament Hamiltonian-path counts.
The linked construction realizes \(M_2=63\), then appending
a cyclic triangle by ordinal sum multiplies the count by three.
That is an exact statement about the **sum** of the addresses.

For prime gaps the units matter. Comparing these addresses as
half-gap caps means comparing \(2a_j=M_j-1,\ 2b_j=M_j+1\)
as full gaps. At \(j\ge1\) the upper cap lands exactly on an
*earlier* threshold:
\[
 2b_j=
 \begin{cases}
   12K_j+10,\quad K_j=(M_j-9)/12 & (j\text{ odd}),\\
   12K_j+4,\quad K_j=(M_j-3)/12 & (j\text{ even}).
 \end{cases}
\]
Indeed \(M_j\) alternates between 9 and 3 modulo 12. The lower cap
hits neither threshold, and neither cap does at \(j=0\).
The indices \(1,5,15,47,141,\ldots\) evolve by \(K\mapsto3K+2\)
from odd to even \(j\), and \(K\mapsto3K\) from even to odd.

**Consequence.** After the prime correction, neither cap crosses
a new threshold relative to the other, whenever \(d\ge2\).
For either \(c=6\) or \(c=12\),
\[
 \left\lfloor\frac{M_j-1-c}{12}\right\rfloor
 =
 \left\lfloor\frac{M_j+1-c}{12}\right\rfloor
 \quad (j\ge0).
\]
Clip negative ceilings to zero when allowing \(K=0\).
For example the full gaps 62 and 64 both give \(K\le4\)
without a switch. These are necessary bounds under a cap on
the second source. The argument supplies no such cap on the
prime sequence, and no tournament is assigned to a prime block.

## Equality after the correction

If \(d\ge2\) and \(G=2h+4\), then \(H=h\), because the heights
at row \(d\) differ from \(h\) by multiples of three. Exactly
two units were paid from the top. The resulting dichotomy uses
**both** consecutive moduli \(h,h+1\).

* A first payment of two leaves the path free through \(d\).
  All \(d+1\) raw half-gaps supporting that height are \(2\bmod h\).
* Otherwise there are two unit payments, at rows one and
  \(t\in[2,d]\). The \(t\) raw half-gaps supporting the height
  just before the second payment are \(1\bmod(h+1)\). On the
  full support at row \(t-1\) every entry is \(1\bmod h\).

Indeed a path carrying \(H'\) for free forces all entries of
its starting cut in its support to be multiples of \(H'\).
Reverse the extensions one at a time. Each new entry is known
modulo \(H'\) by the contiguous known entries and the vanishing
adjacent differences modulo \(H'\). For the first case use this
on row one, then pass up to the raw row using the paid pair.
For the second, use it first on row one through \(t-1\) with
height \(h+1\), then on row \(t\) through \(d\) with height
\(h\). A free stretch of zero length is permitted.

For any odd prime \(\ell\mid h\) in the first case, the
\(d+2\) prime vertices advance by four modulo \(\ell\).
Hence \(d+2<2\ell\), and \(d+2<\ell\) if the initial prime
exceeds \(\ell\). Otherwise there are two multiples of \(\ell\),
or one strictly larger than \(\ell\), respectively.
In the second case the same bounds hold for the \(t+1\) vertices
and each odd prime \(\ell\mid(h+1)\), with step two.

At \(K=K_j\) in the corresponding case, \(h=a_j\),
\(h+1=b_j\). Equality at \(G=M_j+3\) therefore has a mod-five
test. The starting primes are at least seven. If
\(j\equiv1\bmod4\), then \(5\mid a_j\), so \(d\ge3\) forces
two unit payments. If \(j\equiv3\bmod4\), then \(5\mid b_j\),
so whenever there are two unit payments the second must occur
by row three. Both divisibility classes are exact by the period
of three modulo five.

## Controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_chan_pak_consecutive_ladder.py)
uses direct primality tests throughout each listed interval.
Actual prime triples of gaps show local sharpness for two steps.
Starting at 30,427 and 27,107 the half-gaps are respectively
\((2,9,9)\) and \((1,9,8)\), reaching seven with the two different
payment patterns. A delayed second unit payment really occurs at
34,613 with half-gaps \((9,9,1,8)\) and payments \((1,0,1)\).
At 16,759 and 93,761 the triples \((2,12,12)\)
and \((1,12,11)\) reach ten. The exact ladder address \(a_2=31\)
occurs from \((2,1,33)\) starting at 552,397. At depth one the
pair \((1,11)\) starting at 1,949 reaches ten. These blocks do
not assert completion to a clean first-failure wall.

    python3 -B 04-computation/experiments/gilbreath_chan_pak_consecutive_ladder.py

The checker also tests all 271,296 words of lengths three to
five over half-gaps one through twelve. Of 73,408 words whose
prime vertices can avoid zero modulo three, the equality cases
at apex height seven or ten split as 16 with one payment of two
and 92 with two unit payments. It tests the cap arithmetic for
\(0\le j\le100\).
