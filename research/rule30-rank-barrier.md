# All six eastern products can pass the rank tests while the decoded center repeats

**PROVED with FINITE-EXACT controls.** Consider Rule 30 on the sites
\(j\le8\) with a freely prescribed input at site 9. Allow arbitrary
initial data in the west. There is one history with these simultaneous
properties.

1. The center and sites 1 through 8 agree with the actual single
   seed at dates \(0,\ldots,503\). The center eventually has least
   period 64.
2. For **each separately** of the seven streams
   \[
    N_t(j)=x_t(j)x_t(j+1),\quad 1\le j\le6,\qquad
    f_t=N_t(1)\oplus N_{t+1}(2),
   \]
   every length-\(L\) prefix having period \(s>0\) from \(T\) satisfies
   \[
                         L\le 2T+10s.                             \tag{1}
   \]
3. All seven streams simultaneously have unbounded binary cut ranks
   and arbitrarily large signed effective ranks on selected phases.
   On those same late cuts the complete signed center has rank one.

In particular this model satisfies the exact numerical prefix bound
for the actual [joint observation](rule30-rank-neighbor.md). Each
individual stream already has full width-\(d\) rank in the
[two-lag test](rule30-rank-fibonacci.md) whenever the number of starts
is greater than \(10\cdot 2^d\), by the same recurrence proof. This
holds on every sparse subsequence of eligible Fibonacci levels.
All thirty inputs of the [center flip decoder](rule30-rank-flip.md)
are among the six streams, and that decoder remains exactly valid here.

Thus even individual unbounded binary ranks **together** with (1),
the strip equations, and exact local decodability do not imply
divergence of the center rank. A transfer theorem must retain more
of the physical history. This example gives up the initial condition
arbitrarily far west and consistency of the right input with an
infinite east half. **OPEN** whether a transfer holds on the true
singleton. No claim of individual whole-cut effective rank growth is
made for the products.

## The two blocks

Use \(x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1))\).
Drive the eastern strip with the true center and right inputs at
dates 0 through 503. At date 504 the true sites 1 through 8 are
all zero and the true center is one. From date 504
through 511 prescribe zero center and zero right input. Starting
at date 512, concatenate 64-tick blocks, each with center driver
\[
                       0^9\,1^{47}\,00111101.
\]
At the first tick of block \(n\ge0\) put a bit \(z_n\) at site 9,
and use zero at the remaining ticks. Each block starts and ends
with the eight sites zero, for both choices. This is a particular
instance of [the controlled phase construction](rule30-rank-mask.md).
Here the right input really is zero after the pulse, as checked
directly. The center driver is primitive by its unique longest
cyclic run of ones. The whole west follows successively from
\[
   x_t(j-1)=x_{t+1}(j)\oplus(x_t(j)\lor x_t(j+1)).
\]
Only the eastern strip and the center are claimed to match the
entire initial sample. In the west the inversion preserves the
starting triangle \(t+|j|\le503\).

Two 64-step computations give the following exact data. The phase
of a block runs from 0 to 63.

| Stream | \(N(1)\) | \(N(2)\) | \(N(3)\) | \(N(4)\) | \(N(5)\) | \(N(6)\) | \(f\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Phase reading \(z_n\) | 8 | 7 | 6 | 5 | 4 | 3 | 6 |
| Maximum steps to forced zero | 2 | 3 | 2 | 3 | 2 | 2 | 3 |

Every stream has a forced one at phase 63. The last row takes the
maximum over nonzero residues \(s\bmod64\) of the first \(k\ge1\)
with phase \(63+ks\bmod64\) zero in **both** blocks. These marks
will force a long repeat to respect block alignment.

## The first failure of the initial condition

The first extra black site in the initial west is **exactly
\(-504\)** for every choice of the block bits. There is also an
exact accounting of where every freely chosen bit enters the west.

Put \(m_t=(1-c_t)x_t(1)\). Inverting the center gives
\(x_t(-1)=c_{t+1}\oplus c_t\oplus m_t\). Induction in the displayed
inverse rule gives, for \(j\ge1\),
\[
 x_0(-j)=c_j\oplus m_{j-1}\oplus
       H_j(c_0,\ldots,c_{j-1},m_0,\ldots,m_{j-2}).                \tag{2}
\]
Only the term with time advanced by one carries the two newest
variables into the next step. Thus for fixed center the map from
the \(m\) prefix to the initial western bits is triangular with
unit diagonal. A zero initial west prescribes the entire visible
stream uniquely, even without specifying site 9. This retains
initial positions that are discarded by the rank statistics.

At \(j=504\) the true and controlled values of \(c_j\) differ,
and every other input to (2) still agrees. For a second comparison
take two block sequences first differing at block \(n\). The
earliest disagreement at site one is \(t=512+64n+8\), by the
fastest path through the zero background. This is a white center
phase, so \(m_t\) differs. The two initial rows first differ to
the west at \(-(521+64n)\). In particular at most one sequence
of free block choices could match a prescribed whole western row,
and the zero row is already excluded at depth 504.

## A fixed even subsequence and a free odd subsequence

Set \(z_{2i}=\tau_i\), the parity of the binary digit sum of \(i\).
Leave \(z_{2i+1}\) arbitrary. A segment of \(\tau\) of length
\(2r+1\) cannot have period \(r\). Indeed if \(r\) is even, taking
every second letter gives a shorter such segment in \(\tau\) or
its complement by \(\tau_{2i}=\tau_i,\ \tau_{2i+1}=1-\tau_i\).
For odd \(r\), any equal adjacent pair in the first \(r+1\) letters
would give an equal adjacent pair of opposite starting parity after
translation by \(r\). An equal pair cannot start at an even index.
Hence these letters alternate, also incompatible with odd period.

Suppose \(L>1536\) violates (1). On the periodic portion from
\(a=\max(T,512)\) there are more than \(L/2\) dates. The first
phase 63 is within 63 ticks. Three more steps of size \(s<L/10\)
still fit because \(63+3L/10<L/2\). The marks force \(s=64l\).
There are at least
\[
             \max(11,5l-1)\ \ge\ 4l+2
\]
consecutive complete blocks inside \([a,L)\). Indeed its length
exceeds both \(12\cdot64\) and \(5l\cdot64\), and one loses less
than one block at each end. Reading the indicated phase shows that
the corresponding segment of \(z\) has period \(l\), hence period
\(2l\). Its even-indexed subsequence contains \(2l+1\) consecutive
letters of \(\tau\) of period \(l\), impossible.

For \(L\le1536\), allow every output position that can vary in an
odd block to be an independent wildcard, even between comparisons.
For each \(1\le s\le153\) scan backward through comparison dates
\(T\). The first forced mismatch at or after \(T\), plus \(s\),
is an upper bound on \(L\), using 1536 if no mismatch occurs.
The maximum excess of this bound over \(2T+10s\) for the seven
streams respectively is
\[
                     -7,-7,-5,-5,-3,-3,-8.
\]
Larger \(s\) and vacuous repeats already satisfy (1).
This completes the proof uniformly over all odd-block choices.

## Placing high ranks on the same cuts

For \(m=4+i\) set \(z_{2i+1}=U(m)\). For \(l\ge1\) and
\(m=2^{2l}+2^l b+a,\ 0\le a,b<2^l\), take \(U(m)=[a=b]\)
when \(l\) is odd and the binary dot product of \(a,b\) when
\(l\) is even. These intervals are disjoint. Use zero elsewhere.

For a stream whose indicated phase is \(j\), its date
\(128m+64+j\) now reads \(U(m)\) since \(512=128\cdot4\).
In the binary cut with start \(128\cdot 2^{2l}\), width
\(128\cdot2^l\), height \(2^l\), retain low indices \(128a+64+j\).
The binary matrix is the identity at odd \(l\), and the sign matrix
is Walsh with effective rank \(2^l\) at even \(l\). The center's
columns are identical on the whole cut by its period 64.
This gives an explicit loss of rank under the local decoding map.

## Reproduction

    python3 -B 04-computation/experiments/eight_rule30_barrier.py
    python3 -OB 04-computation/experiments/eight_rule30_barrier.py

The [checker](../04-computation/experiments/eight_rule30_barrier.py)
uses scalar Rule 30 updates from the
[strip checker](../04-computation/experiments/eight_rule30_mask.py)
for both pulse choices. The initial orbit is independently generated
as a packed integer. No extrapolation of finite ranks is used.
