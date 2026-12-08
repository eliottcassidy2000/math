# One twin-prime pair, two aliquot rails, and a physical tournament square

This extends the [44 and 200 fibers](../chair44_ford_balance_200_20261208/README.md)
and the [perfect-core twin-prime edge](../perfect_core_twin_edges_20261019/README.md).
No infinitude of twins, universal physical +2 rule, or Chan–Pak proof
is implied.

## 1. A square rail and an exact two-depth twin test

For every prime \(p\ge5\), set \(q=p+2\) whether or not q is prime.
There are three paths to compare:
\[
 s(6p)=6q,\qquad s(3p^2)=q^2,\qquad s(2p)=q+1.
\]
The first is the old perfect-core identity. The second follows
from \(4(p^2+p+1)-3p^2=(p+2)^2\); the odd square form of the
target is not a primality claim. Thus
\[
 s^2(3p^2)=s(2p) \quad\Longleftrightarrow\quad q\text{ is prime}.
\]
In fact \(q^2\) always has the proper divisors \(1,q\), and has
additional proper divisors iff q is composite. The defect on the
failed twin branch is *exactly* the combined length of those
extra divisor rows, with no cancellation.

Examples:
* \(p=7\): \(147\to81\to40\), but \(14\to10\). The extra rows
  of 81 are 3 and 27, contributing the full defect 30.
  This recovers the older 27/40 hinge from a failed twin.
* \(p=11\): \(363\to169\to14\), while \(22\to14\). The old
  Ford reading of \(363=3\cdot121\) had baseline \(121+4=125\);
  the actual square rail adds exactly \(4p=44\) to reach 169.
* \(p=41\): \(5043\to1849\to44\), while \(82\to44\).
* \(p=197\): \(116427\to39601\to200\), while \(394\to200\).

## 2. Core 3 is forced by exact square transport

Let C be a fixed positive integer coprime to the running prime p.
For a prime power exponent e,
\[
 s(Cp^e)=s(C)p^e+\sigma(C)(p^{e-1}+\cdots+p+1).
\]
If at \(e=2\) this is an affine square \((ap+b)^2\) with
\(a,b>0\) as a polynomial (three distinct guarded primes already
suffice), comparing its coefficients gives
\[
 a^2=s(C),\quad 2ab=b^2=\sigma(C),
 \quad b=2a,\quad C=3a^2.
\]
It would require \(\sigma(C)/C=4/3\), and \(3\mid C\). But
\(\sigma(C)/C=\sum_{d\mid C}1/d\), whose terms \(1,1/3\) already
sum to \(4/3\); any \(C>3\) supplies an additional positive term.
Therefore the only core is 3, and \(a,b=1,2\).
For e≥3 there is no fixed core whose whole polynomial is a
positive affine e-th power: comparing constant and linear terms
would give \(b=ea\); the ratio of quadratic to constant
coefficients would then be \((e-1)/(2e)\), not 1.
This classifies polynomial transports, not isolated perfect-power
outputs. It parallels the distinct core-6 linear translation.

## 3. Tournament realization: preserve the two marked edits

If labelled tournaments with counts p and q share a physical
\(+2\) edge reversal, take two copies of the p board and form
their ordered join (all arcs from the first copy to the second).
Every Hamiltonian path is exactly the concatenation of one path
from each copy, so the two independent reversals give the literal
square
\[
\begin{pmatrix}p^2&pq\\pq&q^2\end{pmatrix}.
\]
Add an initial directed triangle to get three copies of every
such path. The move consisting of removing that fixed triangle
and flipping both marked arcs implements the aliquot edge
\(3p^2\to q^2\) on actual tournaments. This is a marked rewrite,
not an induced extension, and its ordered join is not strong.
The full path sets are literal products, so the square does not
assume that numerical counts alone identify a continuation.

We found and replayed ten physical one-edge twin pairs (lower
endpoints \(11,17,29,41,71,101,137,179,191,197\)); each board
and reversal is recorded in the checker. Two important examples:

| Counts | Number of vertices | Shared paths | Lost | Gained |
|---|---:|---:|---:|---:|
| 41 → 43 | 6 | 30 | 11 | 13 |
| 197 → 199 | 8 | 136 | 61 | 63 |

In particular, the very move that builds the 44 square rail
has a changed-path budget of 11 versus 13, the smaller twin
pair in the Ford/aliquot example. This is a verified path
partition, not a claim of a canonical bijection between its
changed path families and the paths of the separate smaller boards.
The twin pair 5,7 gives an actual boundary to universal transfer:
7 is a forbidden Hamiltonian-path count regardless of whether
5 and 7 form a twin-prime pair.

## 4. The dyadic ladder isolates the sevenfold bottleneck

For each \(k\ge1\), a prime p≥5 with \(q=p+2\) satisfies
\[
s(2^k p)-1=q(2^k-1).
\]
Only primality of p is needed for the identity. For a twin pair,
the \(k=1\) stripped output is the upper prime q; the \(k=2\)
output is \(3q\); and the \(k=3\) output is \(7q\).
Whenever a q-count witness is available, the ordered product
realizes every output in this ladder **except possibly the
\(k=3\) rung**: counts 1 and 3 are elementary, and every
\(2^k-1\), \(k\ge4\), is available from the
[centered-spoke construction](../cullen_woodall_carmichael_spokes_20261208/README.md).
The factor 7 itself is forbidden, so that rung asks for a
direct construction rather than multiplying witnesses.
Even assuming infinitely many twins would not supply a general
+2 tournament move or cover primes not lying on twin rails.

Run node replay.cjs for exact divisor sums, the labeled
tournament counts and both changed-path partitions.
