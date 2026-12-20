# Where a long binary run can occur around the actual Fermat predecessor

**PROVED without a primality assumption.** Put \(k=2^n\),
\(m=k/2\), \(Q=2^k\), \(P=Q+1\), \(L=Q/(4k)\) and
\(y=3^{L/2}\bmod P\). We work at \(k\ge256\), in particular
at every \(n\ge33\). A hit is a constant binary run of length
\(\ell=m-8\) in the expansion of \(3^t y/P\) modulo one.
At \(t=0\) such a hit would [exclude the short orbit](fermat-predecessor-run-gap.md)
when \(n\ge33\). Other times have their own
[orientation-dependent test](fermat-predecessor-tripling-windows.md).

Read the first \(k\) binary digits of a nonzero residue \(x/P\)
as the padded bits of \(x-1\), continued by their complement.
Here \(x\) is the positive representative. With
\(H=2^{m+8}\), a run starting after \(i\) digits means precisely
\[
             0< |2^i x|_P\le H ,
\]
since \(P/2^\ell=H+2^{-\ell}\). As usual \(|\cdot|_P\)
is distance from zero. Reduce \(i\) modulo \(k\), which may
negate the representative. Call \(i\) a **head** of a hit
if the centered representative is odd. Every hit has a head:
divide an even representative by two, shifting back one place
at a time. Thus the test includes runs crossing the seam.

Let \(T=k/16\). On every interval of \(T+1\) consecutive
integer times the following statements hold, including intervals
straddling zero. They hold for any nonzero initial residue.

* There are at most **two different heads** over the whole
  interval. At each head the hit times form a consecutive
  interval, possibly empty. Between the first and last hit
  the signed representatives multiply by exactly three
  at each step, without a modular wrap.
* In particular, hits bracketing the prescribed predecessor
  force a hit on it whenever the heads have circular distance
  at most \(k/3\). If bracketing hits fail to force the
  intervening run, the heads must be almost opposite in the
  precise sense of (1) below.
* For the translated affine Collatz branch the identical test
  follows the head \(i+2t\bmod k\). The displacement from one
  is multiplied by \(3/4\), so this spatial shift cancels
  the rotations. In the [Rule 90 representation](fermat-rule90-tripling.md)
  a constant block of \(\ell\) digits is \(\ell-1\) consecutive
  zero adjacent XORs. The extra head condition removes duplicate
  readings of the same long run.

## The integer constraint between two hits

Take times \(t,t+h\) with \(0\le h\le T\), and heads \(i,j\).
Let \(d=(j-i)\bmod k\) in \([0,k)\). Take odd centered
representatives \(r,s\) there, changing the sign of the
second if necessary, so that
\[
                     2^d3^h r\equiv s\pmod P .
\]
When \(d=0\), \(3^h H+H<P\), so this is an equality.
With the same index at both times no sign adjustment is
needed. Every intermediate reading is odd and at most \(H\)
in magnitude. This proves the interval assertion.

For \(d\ne0\), neither \(2^d3^h r-s\) nor
\(2^{k-d}s+3^h r\) can be zero as an integer, by parity.
Both are multiples of \(P\). Hence
\[
  2^d3^hH\ge P-H>P/2,\qquad
  2^{k-d}H\ge P-3^h H>P/2 .
\]
In particular
\[
              m-9-h\log_2 3<d<m+9 .                           \tag{1}
\]
At \(k\ge256\) this places the shorter circular distance
strictly above \(k/3\). For example \(\log_2 3<8/5\) and
\(k/15>9\). Three such positions cannot fit around the circle.

## How restrictive is the requested event?

Here the sampling universe is **all** \(Q\) nonzero residues
as the initial state, without assuming that they are all visited
by the base-three orbit. Let \(M_T\) count starts with at least
one hit between 0 and \(T\) inclusive. Put
\[
              A=H+T\left(H-2\left\lfloor (H+3)/6
                                    \right\rfloor\right).
\]
Then
\[
  kA-k^2(T+1)^2\,2^{38}3^T\ \le M_T\le kA.                     \tag{2}
\]
This also applies to every shorter horizon with that smaller
\(T\). Each head has exactly \(H\) starts on day zero, since
there are \(H\) signed odd integers of magnitude at most \(H\).
Each subsequent day adds exactly the representatives not
divisible by three. Indeed a representative divisible by three
has a previous hit, and conversely a previous hit forces ordinary
tripling by the same-head equality. No earlier visits can be
missed in this count since the hit days are consecutive.
This proves the upper bound.

For an intersection between different heads, fix their times
in order. By (1) the nonzero integer
\(q=(2^d3^h r-s)/P\) has \(|q|\le 2^{17}3^h+1\).
For each \(q\) there are at most
\(1+2H/(2^d3^h)\le 1+2^{18}\) integers \(r\) within the
allowed interval. Each specifies at most one initial residue
by invertibility. Thus fewer than \(2^{38}3^T\) starts are
possible per pair of positions and times. Subtract the sum of
pairwise intersections to get (2).

At one specified time the fraction is therefore asymptotic to
\(256k\,2^{-k/2}\) as \(n\to\infty\). Even throughout the
window it is at most \((T+1)256k\,2^{-k/2}\).
Uniform sampling makes no prediction for a prescribed power of
three. It does show that lower bounds on variation over almost
all starting states would fail to force this event without
information specific to that power.

## Actual base-three controls

**FINITE-EXACT.** The checker computes the actual predecessor
by modular powering and then triples the residue at each step.
All starting positions are included in each maximum.

| \(n\) | longest run at \(y\) | largest run over \(0\le t\le k/16\) | requested length \(m-8\) |
|---:|---:|---:|---:|
|5|7|11|8|
|6|6|7|24|
|7|6|11|56|
|8|7|11|120|
|9|11|14|248|
|10|12|19|504|
|11|10|17|1016|
|12|19|19|2040|

The checker verifies compositeness at every listed index using
[the base-three test](fermat-early-pepin.md). The smaller widths
in the table are direct checks independent of the \(k\ge256\)
bound. Thus a long run is not necessary for compositeness in
general. This does not refute the proposed claim for \(n\ge33\).

Run [the checker](../04-computation/experiments/fermat_dyadic_collision_bound.py).

    python3 -B 04-computation/experiments/fermat_dyadic_collision_bound.py
    python3 -OB 04-computation/experiments/fermat_dyadic_collision_bound.py

It independently compares centered residues and binary runs,
and includes deliberate single and double hits and a return
in displaced Collatz coordinates.

**OPEN.** The interval argument would force a violation at
the actual predecessor from two suitably placed hits.
It gives no existence assertion at that predecessor or on
either side of it for all \(n\ge33\).
