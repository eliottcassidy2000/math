# What consecutive primes do to the four paid dates

**PROVED, asymptotic.** The [wheel lift](GILBREATH-WHEEL-LIFT.md) has a
winner paying at
$$
                 1,\quad 2,\quad T-P_i+3,\quad T+3,
                 \qquad P_i\le T/4 .
$$
On actual consecutive odd primes, **even the first two dates and the
long silence after them** are impossible in a block at rank $O(T)$ for
large $T$. This holds for arbitrary amounts, heights above one, turns,
and later dates. Paying
four times with total Nim weight six at *other* dates remains open.

Use $p_0=3,p_1=5,\ldots$, $g_i=(p_{i+1}-p_i)/2$, $A(t,x)=(D^t g)_x$,
$Dv_i=|v_i-v_{i+1}|$. At a positive site go back to the larger parent.
Read forward, paying the smaller parent's height $m_j$ on the step
into row $j$. Each payment comes off the starting height. The width of
the supporting block on top at time $t$ is $t+1$ gaps.

## A forced payment on this winner

Fix small $\epsilon>0$. Among the first $N$ gaps put
$$
   d=\lfloor c_\epsilon\log\log N\rfloor,\qquad
   U=\lceil N^{17/30+\epsilon}\rceil-1 .
$$
All assertions below use sufficiently large $N$. Suppose the winner
survives at least through $U$ above one. Write $Y$ for its height
there. Then
$$
                     \gcd(Y,m_{d+1},\ldots,m_U)=1.                 \tag{1}
$$
Indeed the actual support of $Y$ has a primitive row-$d$ cut by
[the two-scale prime theorem](GILBREATH-ARITHMETIC-TURNS.md), including
its cited preprint. Apply the [route identity (2)](GILBREATH-ROUTE-GCD.md).
The exponent $7/12+\epsilon$ follows directly from the latter file
and suffices for all the qualitative exclusions below.

In particular the winner has a positive date in $(d,U]$. If there
is just one, its amount is coprime to $Y$. More generally for a
date $v\ge U$ with no positive payment on $(d,v]$, the row-$d$ cut
of its whole support consists of multiples of its height. This last
statement is purely algebraic and applies even after editing the tape.

For the wheel dates take $v=T-P_i+2$. Even if we permit any number
of payments up through $d$, the interval $(d,v]$ cannot be silent.
In the first $N$ gaps such a silence would require
$T\ll_\epsilon N^{17/30+\epsilon}$. The conclusion also holds with
exponent $2/15+\epsilon$ outside the exceptional **source set** in
the two-scale theorem. A wall winner can lie in that set.

**Edits.** If $v\ge\eta N$ for fixed $\eta>0$, manufacturing this
silence at height above one requires changing
$\gg_{\eta,\epsilon} N^{13/15-\epsilon}$ individual top gaps. In the
edited winner's support, the unedited tape contains that many disjoint
blocks with primitive cuts simultaneously through $d$, by the third
part of the same theorem. Each block left untouched still has such a
cut, contradicting divisibility throughout the support. The support
and path can be chosen *after* the edits. This counts required changes
to the input. Many disjoint witnesses can still force only one payment.

## At the wall the last unit comes separately

Write $W_n=A(n,0)$. Consider **all** pairs $s<n$ for which
$$
           W_s=1,\qquad W_{s+1}=\cdots=W_{n-1}=0,\qquad W_n\ge2 .
                                                               \tag{2}
$$
Every first failure has this form. Earlier bad endpoints before $s$
are allowed. With $u=n-s$ the [last-one identity](GILBREATH-FIRST-FAILURE.md)
gives the row-$s$ word $1^u X$ with $X=W_n+1$. Indeed each successive
zero forces the next equal value. The winner through $X$ then pays
one at $s+1$ and nothing later. Also $s=n^{1-o(1)}$ by the same
file's prime period argument applied to the preceding wall bit one.

Take $N=n+1$. The date 1 is paid since both top gaps are positive.
Equation (1) gives a separate payment before $s$. For odd $W_n$,
the [odd wall clock](GILBREATH-ODD-WALL-CLOCK.md) forces an odd
payment $r\le s$ with $r>n^{1-\delta}$ for every fixed $\delta>0$
and all sufficiently large $n$. Thus the following restrictions hold.

* With even $W_n$ there are at least three paid dates. If exactly
  three, they are $1,k,s+1$ with $d<k\le U$ and $\gcd(m_k,X)=1$.
* With odd $W_n$ there are at least four. If exactly four, they are
  $1,k,r,s+1$ with $d<k\le U$, $r=n^{1-o(1)}$, $m_r$ odd and
  $\gcd(m_k,X+m_r)=1$. Thus the late odd payment and the payment in
  (1) cannot be combined into one.

For either parity **one more delayed payment is required** if the
opening already pays at 1 and 2. This uses the arithmetic of the
winner's own supports and remains true with arbitrary mergers of
other winners.

## What a delayed second payment costs in height

Suppose the second positive date is $k>d$. Let $H$ be the height
just after the first payment and $G=H+m_1$ the starting gap in half
units. On the $k$ gaps supporting the winner immediately before $k$,
the row-one cut consists of multiples of $H$ by the route identity.
Consequently every one of these $k$ gaps is $m_1\bmod H$.

**PROVED.** For sufficiently large $k$,
$$
            \prod_{\substack{q\mid H,\ q\text{ odd prime}\\ q\le k+1}}
                 q \ \mid\ m_1 .                                \tag{3}
$$
In fact all $k+1$ prime labels exceed $k+1$. Otherwise the first
label is at most $k+1$, so the block lies among the first $2k+1$
gaps. Its row-one cut must then be primitive by the uniform theorem,
contradicting $H>1$. For each indicated $q$ the labels advance by
$2m_1$ modulo $q$. A nonzero step visits zero within $q$ consecutive
labels. This proves (3). It extends the
[unit-toll small-prime obstruction](../../../research/gilbreath_two_tolls_bertrand_removes_small_prime_exception_20261214.md)
to arbitrary opening amounts in the long-delay regime.

For an odd arrival in (2) with exactly four payments,
$H=X+m_r+m_k\ge6$. Hence **$G\ge9$**, a raw prime gap of at least
18. Indeed $H=6$ forces $3\mid m_1$, $H=7$ forces $7\mid m_1$,
and $H\ge8$ suffices directly. Equality allows only
$(H,m_1)=(6,3)$ or $(8,1)$. In the first case $W_n=3$ and both
intermediate payments are one. The argument uses the number of
positive dates here. A fifth payment can occur early enough to avoid
(3) for the first height.

There is also an exact restriction when $m_1=1$ and $H\le k+1$,
in particular for any fixed starting height and $k\to\infty$. By
(3), $H$ must be a power of two. The unpaid second step requires
repeating one of the two neighboring gaps $1,G$, since its sibling
is a first difference zero. Repeating a gap nonzero modulo three
would visit every residue in three consecutive primes, which all
exceed three here. Hence $3\mid G$, so
$$
           H=2^{2a+1},\qquad G=2^{2a+1}+1.
$$
This combines (3) with the [repetition test for the opening](GILBREATH-POWER-PERIODS.md#a-raw-gap-of-at-least-ten-throughout-the-proposed-wedge).
For example, at fixed $G$ an odd arrival in (2) with **total loss
four** has exactly four paid dates, all of amount one. The only
possible sources start at $9,33,129,\ldots$ in half units. Total
Nim weight four alone would allow larger payments.

## A short candidate list at fixed paid Nim weight

Let $V=\sum_{m_j>0} w(j)$ with
$w(j)=\operatorname{popcount}(j\mathbin{\mathrm{XOR}}2j)/2$, the
number of one-runs. For $1\le n\le N$ count all endpoints satisfying
(2) whose particular winner has $V\le B$. Write
$L=\lceil\log_2(N+1)\rceil$. Up to a fixed initial range the counts
are bounded by
$$
 \begin{array}{c|c|c}
 &\text{upper bound}&B=6\\ \hline
 W_n\text{ even}&\displaystyle\sum_{j=1}^{B-2}\binom{L+1}{2j}
                                      &O((\log N)^8)\\
 W_n\text{ odd}&\displaystyle\sum_{j=1}^{B-3}\binom{L+1}{2j}
                                      &O((\log N)^6).
 \end{array}
$$
Indeed the separate earlier payments each consume at least one
weight. The remaining budget bounds $w(s+1)$, and $j$ one-runs in
$L$ places are specified by $2j$ distinct boundaries. For each $s$
only the next nonzero $W_n$ can qualify. In the odd case even the
**bit tape alone** supplies the list. For each surviving $s$ whose
wall bit is one, take the next wall bit one. For a first failure of
odd height this gives the right address without computing any deep
integer heights.

If the question is restricted to **exactly four** positive dates and
$V\le6$, both parities have the $O((\log N)^6)$ bound. The three
dates preceding $s+1$ use at least three units of weight. If the
individual weights remain $1,1,2,2$ as in the lift, $w(s+1)=2$
leaves only $\binom{L+1}4$ possible last dates.

**OPEN.** Neither count has to be zero. The true height loss is
$\sum m_j$, and timing alone does not force that sum up to $G-1$.
The unresolved case already includes an even arrival of height two
through $X=3$. Here the odd wall clock does not apply.
