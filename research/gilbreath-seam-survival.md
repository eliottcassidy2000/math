# Which odd payments can reach the last one in a Gilbreath strip?

**PROVED.** In the \(6\to4\to3\to2\) branch at *any* entrance
depth, a paid even child cannot itself occur on the selected
winner. There is a weaker way it could still matter. It could
supply the last one that the three pays. If \(K>0\) such children
survive on the larger-parent path to that one, then a **different**
raw half-gap strictly to the left of the winning six is at least
\(6K+2\). If this second path crosses from the strip into the
marker at or after the entrance, the lower bound is \(6K+5\).
The two paths are then disjoint back to their sources, in either
case. For the last wall run of width \(p\),
\[
                    K\le\left\lfloor(2^{p-1}+2)/6\right\rfloor.
\]
In fact \(K=0\) for \(p\le3\), and \(K\le1\) for \(p=4\).

**FINITE-EXACT.** Even on a block of consecutive primes, two such
payments can disappear while the three dodges an actual tie.
The example starts at \(1,695,352,277\). It has a clean wall
up to the first failure in the shifted block. The origin at three
is not retained. This makes a transfer based on local adjacency
and a clean wall alone **REFUTED**. The question for the entire
prime prefix remains **OPEN**.

## Larger-parent paths and the last switch

Write \(g_i=(q_{i+1}-q_i)/2\) for the half-gaps of consecutive
odd primes, starting at three unless specified. Let \(A(t,i)\)
be their order-\(t\) absolute difference in column \(i\). Use
the [seam notation and strip lemma](gilbreath-seam-payments.md).
At the first nonbinary wall time \(N\), let \(s\) be the last
preceding wall one and \(p=N-s\). Row \(s\) is \((1^p,3)\).
The selected winner reaches three at row \(u\) and carries it
through row \(s\) without paying. Throughout \(u\le t\le s\)
write
\[
 m_t=A(t,p-1),\qquad d_t=A(t,p),\qquad
 3\nmid m_t,\quad 3\mid d_t,\quad m_s=1 .
\]
For \(u\le t<s\) we have \(m_{t+1}=|m_t-d_t|\).
A paid date means **both** \(m_t,d_t\) are odd. This charges
an odd amount into the positive even cell \(m_{t+1}\). It is in
column \(p-1\), while the selected winner stays at or to the
right of \(p\) until row \(s\). Its larger-parent ancestry cannot
lead through this child. The [odd paths to the three](gilbreath-seam-to-winner.md)
instead run horizontally and forward to a rejected comparison.

Follow the unique larger parents of \(m_s\). Say a paid child
survives if this path contains it. Define
\[
 r=\max(\{t:u\le t<s,\ d_t>m_t\}\cup\{u-1\}),
 \quad J=\sum_{t=r+1}^{s-1}(d_t\bmod 2),\quad
 C=\sum_{t=r+1}^{s-1}\lfloor d_t/6\rfloor .
\]
Let \(z=1\) if \(r\ge u\) is itself paid, zero otherwise.
**Exactly the paid dates \(t\ge r\) survive.** Indeed from the
last one we stay on column \(p-1\) until stepping back to
\(d_r\) if \(r\ge u\). From there every earlier parent has
column at least \(p\). Thus
\[
       m_{r+1}=1+3J+6C,\qquad K=z+\lfloor J/2\rfloor.          \tag{1}
\]
The first identity sums the ordinary subtractions on the suffix.
The second follows by reading the suffix backward from odd one.
The odd drivers toggle the marker parity, and every second one
lands on an odd marker when stepping back.

If there is no switch, \(m_u\ge6K+1\). Otherwise
\(m_r=d_r-m_{r+1}\equiv2\bmod3\). For \(z=0\),
\(m_{r+1}\ge6K+1\), \(m_r\ge2\). For \(z=1\), \(J\) is odd,
\(m_{r+1}\ge6K-2\), and \(m_r\ge5\). Either way
\[
                         d_r\ge6K+3.                           \tag{2}
\]
The scalar bounds are sharp. Starting from seven with drivers
\((3,3)\) gives one survivor without a switch. Starting from five
with \((9,3)\) gives one at a switch. Starting from one with
\((3,3)\) gives none. These are claims about the scalar recurrence.

## The separate source and the wall bound

At positive height an ancestor never has smaller height. With
no switch the source of \(m_s\) must therefore be at least
\(6K+2\), since the row-one comparison pays a positive raw gap.
With a switch its path goes through \(d_r\). All entries of
row \(u-1\) from column \(p\) onward are one modulo three.
Indeed their adjacent differences are divisible by three, and
one entry is the incoming four. Thus the ancestor there is at
least \(6K+4\) by (2), and the source is at least \(6K+5\).
For \(K>0\), in each case the marker path already exceeds six
on reaching row \(u\) backward. Up to its exit from the marker
it is strictly left of the winner. Above the exit it is too
large to coincide with the winner. Two such paths cannot reverse
order without meeting, since each backward step stays or moves
one place right. This proves strict order even at the top.
On primes the conclusion concerns an actual prime gap of at
least \(12K+4\), or \(12K+10\) with a switch.

The clean wall gives \(A(t,j)\le2^j\) whenever \(t+j<N\),
by induction using
\(A(t,j)\le A(t,j-1)+A(t+1,j-1)\).
Apply this to \(m_{r+1}\ge6K-2\). For example, at
\(N\ge268,992,510\) at least
\[
           \max(0,8190-\lfloor(2^{p-1}+2)/6\rfloor)
\]
of the [forced payments](gilbreath-seam-payments.md) lose even
this secondary route. For every fixed \(p\), all but a bounded
number are lost while the number forced grows at least as
\(\log^* N\) by [the prime valuation argument](gilbreath-seam-valuations.md).
No upper bound on the entrance date was used in (1) or (2).

## Exact projection onto the last \(p\) wall columns

**FINITE-EXACT.** Start with the vector \(y=(1,\ldots,1)\)
of length \(p\) on row \(s\), retaining columns zero through
\(p-1\). To step backward enumerate \(x_0=0,1\), then
\(x_{i+1}=x_i\pm y_i\ge0\). Put \(a=x_{p-1}, b=y_{p-1}\).
For a continuing marker path require \(a\ge b,\ a=1\bmod3\).
Its driver is \(a-b\). At the terminating switch instead require
\(a=2\bmod3\), with driver \(a+b\). In both cases add one
precisely for \(a\) odd and \(b\) even.

Keep the greatest total attained at each continuing vector and
revisit it only on strict improvement. There are finitely many
vectors by the wall bound. At a positive increment the last
coordinate increases strictly and it never decreases along a
continuing path, so no cycle increases the score. The results
bound genuine paths since we relaxed all constraints on the
columns to the right beyond the scalar driver condition.

| \(p\) | Continuing vectors | Maximum without switch | Maximum with switch |
|---:|---:|---:|---:|
|1|1|0|impossible|
|2|2|0|0|
|3|6|0|0|
|4|10|1|1|
|5|140|2|2|
|6|972|4|4|
|7|17987|6|7|

## Consecutive-prime controls

Starting at \(1,695,352,277\) the half-gaps through
\(1,695,352,429\) are
\[
                 1,2,3,1,3,2,6,7,8,9,10,14,10 .
\]
The wall reads \(1,1,0,1,0,0,1,1,1,0,0,0,2\).
Here \(u=2,s=8,p=4\). The columns from row two through eight are
\[
 (m_t)=(1,2,2,1,1,2,1),\qquad (d_t)=(3,0,3,0,3,3,3).
\]
The first payment, at row two, occurs beside the triple
\((3,3,0)\) in columns four through six. The middle three
takes the zero on the right, leaving zero from the rejected
tie on the left. The other payment, at row six, uses the
selected three itself in the comparison on its rejected side.
At row seven the marker path switches to that three, erasing
both even children from its ancestry. The two paths agree
backward from row seven all the way to the six.
A shorter control starts at \(3,462,287\) with half-gaps
\(1,2,4,3,2,6,7,3\), losing its single paid child.

Run the [checker](../04-computation/experiments/gilbreath_seam_survival.py)
from the repository root.

    python3 -B 04-computation/experiments/gilbreath_seam_survival.py
    python3 -OB 04-computation/experiments/gilbreath_seam_survival.py

It verifies primality and every intervening composite by trial
division in the two intervals, recomputes the wall and both paths,
and performs the finite projection above. Independently it traces
all 253,903 scalar strips with zero through six drivers from
\(\{0,3,6,9,12\}\) and initial marker one through thirteen.
Of these, 35,155 end at one and 2,865 have a survivor.
