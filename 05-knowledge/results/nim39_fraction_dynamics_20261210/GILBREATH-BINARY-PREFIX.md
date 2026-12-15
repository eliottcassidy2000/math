# A binary prefix before an even wall failure

**PROVED.** If the first wall failure has even height $h$, write $s$ for the last earlier one, $n$ for the failure time, $u=n-s$ and $X=h+1$. Suppose the winner arriving at $(s,u)$ has stayed at $X$ since row $j$. Two constraints hold on that same history.

* On **any** tape, no run of $u$ earlier wall zeroes can start at or after $j$ and end before $s$. A run of $u-1$ zeroes there forces a binary prefix of length $u$.
* On the **consecutive odd primes**, for every fixed $0<\delta<1$ and all sufficiently large $n$, a binary prefix of length $u$ at **any** row $j\le t\le n^{1-\delta}$ forces $h\le u$. In particular if $h>u$, the plateau must start after every such early run of $u-1$ zeroes.

Here a binary prefix consists of entries in $\{0,1\}$ in columns $0,\ldots,u-1$. In the second assertion the row must be at most $s$. There is no fixed upper bound on $u$ or $h$. On synthetic positive tapes the threshold $h=u$ is attained with a genuine constant winner at $u=2$, and under the divisibility hypothesis alone for every odd prime $u+1$. The proof also gives a bound for nonbinary prefixes.

## The strip determines a marker and a deadline

Use $A(0,i)=g_i$, $A(t+1,i)=|A(t,i+1)-A(t,i)|$ and $W_t=A(t,0)$, with $g_0=1$ and all $g_i$ nonnegative integers. A first failure means $W_n=h\ge2$ and $W_i\in\{0,1\}$ for $i<n$. By the [last-one identity](GILBREATH-FIRST-FAILURE.md), row $s$ begins with $u$ ones followed by $X$. In particular the marked winner at $(s,u)$ is on the actual wall route. The [route gcd identity](GILBREATH-ROUTE-GCD.md) gives
$$
        X\mid A(j,i)\quad (u\le i\le n-j).
$$
Indeed the winner from $j$ to $s$ subtracts only zeroes. We need only this divisibility, which persists on each remaining row through $s$ in the indicated cone. Column $u-1$ therefore satisfies
$$
         A(t,u-1)\equiv\pm1\pmod X\qquad(j\le t\le s).
$$
At row $s$ the value is one, and a neighbor divisible by $X$ preserves the residue up to sign under each fold.

If $W_t,\ldots,W_{t+r-1}$ all vanish then $A(t,0),\ldots,A(t,r-1)$ all vanish, by triangular inversion. Thus $r=u$ is impossible within $[j,s)$. For $r=u-1$ the next entry $A(t,u-1)$ equals $W_{t+u-1}$, hence one by the marker and prior safety. For $u=1$ the empty run means simply that $W_t=1$ on $[j,s]$.

For $j\le t\le s$ let $v$ be the first row at least $t$ with $A(v,u)>0$. It exists by row $s$. If $v=s$ then
$$
       A(t,i)=0\quad(u\le i\le n-t-1).                    \tag{1}
$$
This is triangular inversion again, this time in column $u$.

**Prime deadline.** Let $p_0=3,p_1=5,\ldots$ be consecutive primes and $g_i=(p_{i+1}-p_i)/2$. For any fixed $0<\delta<1$, if $u,t\le n^{1-\delta}$ then $v<s$ for all sufficiently large $n$. In fact
$$
                      v<n^{1-\delta/2}.                    \tag{2}
$$
To see this, suppose $v\ge n^{1-\delta/2}$. The zero string before $v$ implies $A(t,i)=0$ for $u\le i<u+v-t$. Modulo two this says that the $t$th forward differences vanish on the input gap bits from $u$ through $u+v-1$, at all supported starts. Applying more differences to the least power of two $P\ge\max(1,t)$ gives period $P$ there, by $(1+z)^P=1+z^P$ over $\mathbf F_2$. This contradicts [mismatch in every fixed power band](../../../research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md), using ranks from $n^{1-7\delta/8}$ to $n^{1-5\delta/8}$, with the rounding in that theorem. The same argument forces an **odd** reading in column $u$ between $t$ and $\lceil n^{1-\delta/2}\rceil-1$ whenever the column extends that far, by using triangular inversion modulo two.

To conclude $v<s$, observe that $s=n-u\sim n$ in this regime. For the headline claim the only potentially excluded case is $u<h$. Then $u$ is bounded by the maximum input gap, at most $n^{21/40+o(1)}$ in half units by the [cited prime-gap estimate](GILBREATH-MAXIMUM-CUTS.md). We can thus replace $\delta$ by $\min(\delta,1/4)$ and apply (2). No assumption about the distribution of runs in the wall forecast is necessary.

**Deadline on the selected winner.** If $u\le n^{1-\delta}$, the first row $r\ge j$ at which the constant winner itself occupies column $u$ satisfies $r> n^{1-\delta}$ for large $n$. Indeed thereafter it must stay in that column through $s$, since a winner only stays or moves left on each step. Thus $A(k,u+1)=0$ for $r\le k<s$ by zero payment. The same inversion and power-band contradiction now apply one column farther right (use $\delta/2$ to absorb the extra column). Consequently if $t\ge j$ and $\max(u,t)\le n^{1-\delta}$, the first positive entry in (2) is on a different path from that selected winner. Apply the arrival bound with exponent slack $\delta/2$.

## A moving zero trace forces unweighted turns

**PROVED.** On the actual odd-prime tape take any path through depth $T$, with column $y_k$ at row $k$ and $e_k=y_{k-1}-y_k\in\{0,1\}$. Let $a_k$ be the [delayed interpolation bit](GILBREATH-TURN-RANK.md), for $1\le k<T$. It reads the skipped parent's parity if $e_k=e_{k+1}$, and the retained parent's parity otherwise. Write $C_{j,T}=\sum_{j<k<T}a_k$ for any $0\le j<T$. Each bit costs **one**, irrespective of the [Nim weight of its date](NIM-TURN-MISMATCH.md).

* If $\max(j,y_j)\le T^{1-\delta}$ for fixed $0<\delta<1$, then $C_{j,T}\to\infty$ uniformly. **CONDITIONAL** on attainment of the supremum of real parts of nontrivial zeros of $L(s,\chi_4)$, one has $C_{j,T}\gg_\delta\log T$ in this range.
* Unconditionally, if $\max(j,y_j)\le\exp((\log T)^\gamma)$ for fixed $0<\gamma<1$, then $C_{j,T}/\log\log T\to\infty$ uniformly.

On the marked plateau ending at $T=s$ these are exactly counts of **unpaid turns**. The retained height is odd, and the skipped sibling is always zero. In particular $y_j-u\ge C_{j,s}/2$, since every change of direction uses a leftward step and each step borders at most two changes. The location requirement is on the **earlier** column $y_j$. No comparably small value of $y_j$ follows just from knowing the endpoint $u$.

For the proof take integers $1\le a\le b<T$ and suppose $a_k=0$ throughout $[a,b]$. The formula for the observed column is
$$
    a_k=A(k-1,L_k)\bmod2,\qquad L_k=y_k+1-e_{k+1},
    \qquad L_k-L_{k+1}=e_{k+2}\quad(k<b).
$$
The next observation in the direction of smaller depths is always one of the two parents. Thus the whole base of the subtriangle is even,
$$
     A(a-1,i)\equiv0\pmod2\qquad(L_b\le i\le L_b+b-a).
$$
Indeed an even cell has parents of equal parity. At each step, one observed even parent forces parity zero throughout the row of parents of the current even interval. Raising this base to dyadic depth as in (2) gives gap-bit period $P\le 2a$ throughout $[L_b,L_b+b-1]$.

In particular suppose $y_b\le a$ and $b=\lceil a^d\rceil-1$ for fixed $d>1$. The interval contains all gap ranks from $a^{d_1}$ through $a^{d_2}$ for any fixed $1<d_1<d_2<d$ and large $a$, contradicting the same power-band mismatch. Under the [attained-edge estimate](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) we may use $b=\lceil K a\rceil-1$ for a fixed sufficiently large $K$. Indeed take the prime-value interval $[Y,CY]$ of that estimate with $Y=D a\log a$. By prime counting, its ranks are between $(D+o(1))a$ and $(CD+o(1))a$. Choose $D>2$ large enough for $2a\le cY/(2\log Y)$ in that estimate and then $K>2CD$.

Start beyond $\max(j,y_j)$ and pack consecutive disjoint step intervals of this form, each ending before $T$. The hypothesis $y_b\le a$ is automatic by monotonicity. Starting at $\lceil 2T^{1-\delta}\rceil$, the number of power intervals eventually exceeds any prescribed constant by choosing $d$ close enough to one. The fixed-factor intervals give $\gg_\delta\log T$. Starting at $\lceil 2\exp((\log T)^\gamma)\rceil$, the power intervals give at least
$$
              \frac{(1-\gamma)\log\log T}{\log d}-O_d(1)
$$
by iterating $\log a_{i+1}\le d\log a_i+\log2$. Send $d$ down to one for the stated divergence. This argument also works with $C_{j,T}+E$ on a tape with $E$ individual prime-sign edits before forming the gap bits. The prime ranks used to force a mismatch lie strictly between $a+1$ and $b-1$ for each interval, so distinct intervals with no observed one require distinct edits.

## How much can the first positive entry lose?

For $0\le i<u$ put $R_i=\max_{i\le k<u}A(t,k)$. From $t$ until $v$, the first $u$ columns evolve with right neighbor zero. Hence every column $i<u$ at $v$ is bounded by $R_i$. Follow the diagonal starting at $A(v,u)=H$, through $A(v+1,u-1)$ and down to $W_{v+u}$. Its successive opposing heights are
$$
        c_r=A(v+r-1,u-r)\le R_{u-r}\qquad (1\le r\le u).
$$
Their full inputs in row $v$ lie in columns $u-r,\ldots,u-1$. Since each fold $z\mapsto|z-c_r|$ leaves at least $z-c_r$, when $v<s$ we have
$$
              h=X-1\le H-1\le\sum_{r=1}^u c_r
                         \le\sum_{i=0}^{u-1} R_i .         \tag{3}
$$
Here $H$ is a positive multiple of $X$, and $v+u<n$ gives the upper bound one on the endpoint. This proves the asserted $h\le u$ for a binary prefix. In general (3) holds for every $j\le t\le s$ with $v<s$, and therefore for every early $t$ in (2).

In the binary case the precise cost test is available before following the diagonal. With $a_i=A(v,i)$ for $0\le i<u$,
$$
 c_r=\bigoplus_{k\subseteq r-1}a_{u-1-k},\qquad
 W_{v+u}=\max\!\left(H-C,\ (H-C)\bmod2\right),\qquad
 C=\sum_{r=1}^u c_r .
$$
The subset relation is on binary digits. The sibling cones use only binary values, so the first formula is Pascal parity on the reversed prefix. A zero does nothing, and a one decrements a positive value and then toggles between zero and one. This gives the second formula with the residue taken in $\{0,1\}$.

If $h=u$ and $v<s$, equality throughout (3) forces $H=X$ and $c_r=1$ for every $r$. Inverting the binary Pascal transform gives $A(v,0..u-1)=0^{u-1}1$. The diagonal pays one on every step and ends at $W_{v+u}=1$, so necessarily $v+u\le s$. This diagonal is an earlier test of the same divisible strip. The later winner arriving at $(s,u)$ need not pass through $(v,u)$, so its bill cannot be increased by these $u$ payments.

## Equality from a column of simplex numbers

**A genuine plateau on a positive tape.** The input $(1,1,2,5,5,5)$ gives the successive rows $(0,1,3,0,0)$, $(1,2,3,0)$ and $(1,1,3)$, then $(0,2)$ and $(2)$. The marked three stays at column two from $j=t=v=1$ to $s=3$, with $h=u=2$. Here the two losses in the earlier diagonal use the same initial three as the selected winner, but take different outgoing edges.

**PROVED for synthetic positive tapes.** Take any odd prime $X=u+1$ and let $n=2u+1$. Prescribe
$$
  A(1,i)=\binom{i+1}{u}+u\,\mathbf1_{i=2u}
       \quad(0\le i\le2u),\qquad
  g_0=1,\quad g_{i+1}=g_i+A(1,i).
$$
The first row starts with $0^{u-1}1$. Its entries from $u$ onward are divisible by $X$. Indeed modulo $X$ the coefficient of $z^u$ in $(1+z)^{X+r}$ equals that in $(1+z)^r$ for $0\le r<X$, so only the final $r=u$ gives one and the added $u$ cancels it.

For $0\le k\le u$ the rows are
$$
          A(1+k,i)=\binom{i+1}{u-k}+u\,\mathbf1_{i=2u-k}.
$$
Each row before $k=u$ is nondecreasing, and ordinary forward differences reduce the bottom binomial index by one. At $s=u+1$ the row is $1^u,X$. Thus the wall has remained binary through $s$, then has $u-1$ zeroes and fails at $n$ with $h=u$. The first positive entry in column $u$ from $t=1$ occurs immediately, with $v=1$ and $v+u=s$. For $X=3$ the input is $(1,1,2,5,11,23)$. This family attains (3) with divisibility from row one. The winner reaching $(s,u)$ follows the right edge and pays positively in its last step, so it has no constant plateau from row one.

The prime condition is exact for divisibility of **this** binomial strip. For composite $X$, with least prime divisor $p$, its reading at $i=u+p-1$ is $\binom{X+p-1}{p}$. In $X(X+1)\cdots(X+p-1)/p!$ the $p$-adic valuation is one less than that of $X$, and this is before the modified final cell. These synthetic gaps grow by construction. They give no claim about consecutive prime labels.

**OPEN.** A late entrance into the divisible strip, a prefix that remains nonbinary, or even a failure of height two with $u\ge2$ can escape the bound. An independent argument forcing the relevant early small prefix and a stronger loss test in the small-height regime would be needed to exclude all first failures.
