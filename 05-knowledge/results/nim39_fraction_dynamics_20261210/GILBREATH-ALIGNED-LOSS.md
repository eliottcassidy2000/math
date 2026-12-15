# What the prime labels charge when a single winner turns near a dyadic grid

**PROVED.** The [one cheap switch among 484](GILBREATH-SOLE-SWITCH.md) is impossible on consecutive primes **from its own path data alone**. At the original depth, fixing the switch position and four payments, the winner needs at least **eight different pairs of residues** on its unpaid turns at three outside the common pair modulo 16. The expanded example at depth 2,099,208 needs at least **512** outside the common pair modulo 1,024. These are necessary conditions on any prime realization. Neither number counts the other switches.

More generally fix any number of allowed position intervals. Even with an arbitrary number of turns, arbitrary changes of direction between blocks and growing errors in both coordinates, the **paid Nim weight tends to infinity** if all unpaid odd turns are near the grid in the sense below. Under the attained-edge hypothesis the **number of distinct payment dates** also tends to infinity. This last implication with no control of binary runs and no hypothesis on zeros remains open in the full growing-error regime.

## Two residues of one turn

Use the [path interpolation (1)](GILBREATH-PATH-BLOCKS.md) on the odd primes $p_0=3,p_1=5,\ldots$. Put $f_i=(p_i-1)/2\bmod2$, $g_i=(p_{i+1}-p_i)/2$, $A(t,x)=(D^t g)_x$ for adjacent absolute difference, $W_n=A(n,0)$. Trace **one** positive winner backwards to the larger parent each time. Write $x_j$ for its column at date $j$, $v_j=x_j+j$, $d_j=v_j-v_{j-1}\in\{0,1\}$ and $d_{n+1}=0$. Write $m_j$ for the other parent's height. The integer loss is exactly $\sum m_j=g_{x_0}-W_n$.

With $P_j(z)=\binom zj\bmod2$ extended periodically to negative arguments, for $0\le i\le n$ the formula is
$$
 f_i=a_0+\sum_{j=1}^n a_j P_j(v_j-i),\qquad
 a_j=m_j+(d_j+d_{j+1})A(j,x_j)\pmod2.                         \tag{1}
$$
Hence every nonconstant term comes from a **paid date** $m_j>0$ or a **free odd turn** $m_j=0$, $A(j,x_j)$ odd, $d_j\ne d_{j+1}$. At the initial backward step use the specified virtual direction. For an even wall value this convention contributes no free turn.

Fix any dyadic $B$ and rectangle of labels $i=L+yB+z$, $0\le z<B$. For each date record
$$
                 (r,c)=(j\bmod B,\ (v_j-L)\bmod B).
$$
Dates below $B$ drop out on XOR of adjacent rows. For $j=qB+r$, $v_j-L=hB+c$, the entire mask factors as
$$
 P_j(v_j-i)=P_r(c-z)\ P_q(h-y-1_{z>c}).                          \tag{2}
$$
This is the binary submask rule with one borrow. For **all** dates with the same record the row span is contained in the span of just two words, $P_r(c-z)$ restricted respectively to $z\le c$ and $z>c$. If $c<r$ or $c=B-1$ the cost is at most one. In particular $L\equiv1$ and $x_j\equiv0\bmod B$ always cost at most one **per distinct date residue**, even when the actual columns are far apart.

## The 484-switch calculation

Use the [finite prime panels](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction) with $L=B+1$, $B+9$ rows, differenced rank $B$, and $n\ge B+(B+9)B$. Suppose $W_n=2$, and the payments are at
$$
                        1,\quad 2,\quad k,\quad b
$$
with the last two of amount one. Thus the winner has height four from row two to $k-1$, three from $k$ to $b-1$ and two from $b$ on. For a first failure $b=s+1$ with $s$ the last earlier one and $x_s=n-s$, by the [last-one identity](GILBREATH-FIRST-FAILURE.md). Hence $v_b=n$. Assume $k\equiv b\equiv n\equiv R\bmod B$ and $x_k\equiv0\bmod B$.

The early dates disappear. The two late payments and **every** free odd turn with $(j,x_j)\equiv(R,0)$ together cost at most one. Consequently the other free turns at three occupy at least
$$
                       \left\lceil (B-1)/2\right\rceil=B/2        \tag{3}
$$
different pairs $(j,x_j)\bmod B$, since these determine $(r,c)$ bijectively. If the position of the selected switch is unrestricted, discard one from this lower bound to allow for its date. No turning assumption has been made in deriving (3).

| Synthetic example | $n$ | $k$ | $b$ | $x_k$ | $B$ | Required outside pairs on primes |
|---|---:|---:|---:|---:|---:|---:|
| [Original](GILBREATH-SOLE-SWITCH.md) | 16,402 | 18 | 16,386 | 8,224 | 16 | 8 |
| [Minimum source](GILBREATH-SINGLE-BRANCH.md) | 262,404 | 260 | 262,148 | 131,584 | 256 | 128 |
| [Longer separation](GILBREATH-SINGLE-BRANCH.md) | 2,099,208 | 2,056 | 2,097,160 | 1,052,672 | 1,024 | 512 |

Each synthetic count outside is **zero**. Indeed the dyadic expansion repeats a single direction on every group of $Q$ steps after $k$, with $B\mid Q$. The group ending at $b$ is also complete. At each boundary the date and column return to the same residues. The construction may change any whole group's direction without spoiling this arithmetic as long as the stated endpoint data are retained. All internal changes before $k$ after row two have even active height. The calculation therefore also excludes unrelated consecutive-prime lifts of these path data, even with no sparse row and with arbitrary early payment amounts.

The [odd-parent decoder](gilbreath_odd_parent.py) also checks this directly on all three cuts. Each has **541 free turns at three**, all sharing one residue pair, even modulo the full spacing $Q$. In the last example the obstruction to retaining the same number of turns is especially tight. At least 512 of the 541 would have to represent distinct outside pairs. A different [prime calculation allowing arbitrary turn locations](GILBREATH-ODD-PARENT.md#what-happens-on-consecutive-primes) rules out these specific dates throughout its finite range.

## How far must the path move, or how much must it pay?

**PROVED given the same finite rank panels.** Take any positive wall winner at depth $n\ge B+(B+9)B$ for one of the panel widths. Write $R=n\bmod B$ and partition the steps $R+1,\ldots,n$ into consecutive groups of $B$. Let $M$ count the groups containing **both** directions. Let $E$ be the sum of the minority direction counts in the groups, equivalently the number of individual step changes needed to make each group constant. Count positive payment dates $j\ge B$ with $j\not\equiv R\bmod B$ by $P$. Then
$$
       \boxed{\quad 3M+P\ \ge\ B/2,\qquad 5E+2P\ \ge\ B-R-1.\quad} \tag{4}
$$
These two bounds are simultaneous. A mixed group can contain as many as $B-1$ internal turns. At width 16,384 and depth at least 268,599,296 a winner with at most four paid dates therefore needs at least **2,730 mixed groups**. There is no hypothesis on how many switches feed the surrounding cone.

It suffices to group just a suffix beginning at $a+1$, $a\equiv R\bmod B$, provided all contributing dates with $B\le j<a$ are counted in $P$ (in particular this holds when there are none). For the four-payment route in (3) use $a=k$ and $P=0$, even if $x_k$ changes. The steps after $b$ are straight with $b$ on a group boundary. Thus the steps from $k+1$ through $b$ alone must contain the following defects relative to *any* choice of one direction per group.

| Width $B$ | $R$ | Mixed groups at least | Individual changes at least |
|---:|---:|---:|---:|
| 16 | 2 | 3 | 3 |
| 256 | 4 | 43 | 51 |
| 1,024 | 8 | 171 | 203 |

**Proof for whole groups.** Reading backwards from $v_n=n$, each constant group preserves the right endpoint modulo $B$. Therefore the boundary dates use at most $M+1$ records in (2), one of which, at $n$, costs at most one. Their combined rank is at most $2M+1$. Nonboundary dates on constant groups require payment to contribute, costing at most $2P$ including any earlier paid terms.

The **entire interior** of a mixed group costs at most four. In (2) the high order $\lfloor j/B\rfloor$ takes at most two consecutive values $q,q+1$. The high argument before subtracting $y$ is $\lfloor(v_j-L-z)/B\rfloor$ and ranges over at most three consecutive integers $h$ since the range of $v_j$ has length at most $B$. By Pascal,
$$
 P_q(h-y)=P_{q+1}(h+1-y)+P_{q+1}(h-y).
$$
All columns from this group therefore lie in the span of at most **four** high words indexed by $h$ and its successor, regardless of the low factors and coefficients. Adjacent row XOR cannot increase rank. Thus $B\le6M+1+2P$, which gives the first inequality by integrality.

**Proof for individual changes.** Compare to a nearest constant direction in each group. At nonboundary dates only payments and turns adjacent to changed steps can contribute, with cost at most $2P+4E$. On the boundaries the phase $c$ in (2) equals $R-1+t\bmod B$, where the signed suffix discrepancies $t$ range in $[-e_-,e_+]$ with $e_-+e_+\le E$. This follows by summing the unit errors backwards from the common endpoint. Before splitting at the borrow, the column words $P_R(c-z)$ belong to the space spanned by $P_i(-z)$, $0\le i\le R$, by Vandermonde.

If $E\ge B$ the second inequality is immediate. Otherwise the borrow split adds at most $E$ coordinate vectors. Without wrapping, on $z\le c$ the mask vanishes unless $z\le c-R=t-1$. A wrap below zero gives a short suffix $z>c$ of length at most $e_-$. A wrap above $B-1$ gives $c<R$ and a zero prefix. Thus it suffices to add the first $e_+$ and last $e_-$ coordinate vectors to the unsplit space. The boundary cost is at most $R+1+E$, giving the second inequality.

## Allow errors and many different direction words

Take a dyadic $Q\le n$, tending to infinity. Choose $1\le D<Q/8$ and at most $J$ centers $c_\ell\bmod Q$. Call a free odd turn covered if
$$
               |j|_Q\le D,\qquad \min_\ell |v_j-c_\ell|_Q\le D,   \tag{5}
$$
where $|a|_Q$ is circular distance from zero. The centers may depend on the path. Using $x_j$ instead of $v_j$ in the hypothesis costs only a doubling of $D$. Let $U$ contain all paid dates and all uncovered free odd turns. In both sums below one can **ignore every date below** $H$, the least power of two strictly greater than $D$. Define
$$
 V=\sum_{j\in U,\ j\ge H}w(j),\qquad
 M=\#\{j\in U:j\ge H\},
 \quad w(j)=\tfrac12\operatorname{popcount}(j\operatorname{\,XOR\,}2j).
$$

**PROVED uniformly on consecutive primes.** For fixed $J$ and $0<\eta,\gamma<1$,
$$
 \begin{array}{ll}
 D\le Q^{1-\eta} &: V\longrightarrow\infty,\\
 D\le \exp((\log Q)^\gamma) &: V/\log\log Q\longrightarrow\infty.
 \end{array}                                                     \tag{6}
$$
**CONDITIONAL** if the supremum of real parts of nontrivial zeros of $L(z,\chi_4)$ is attained, for $D\le Q^{1-\eta}$ one has
$$
                V\gg_{\eta,J}\log Q,\qquad M\longrightarrow\infty. \tag{7}
$$
When all free odd turns are covered, $V$ counts only real positive payment dates with their binary one-run weights and $M$ lower bounds the integer loss. If each payment date has at most $K$ runs, the loss is at least $V/K$ in this case, unconditionally. In general large $V$ alone is insufficient to infer large loss.

### Removing the covered terms on the prefix

Look only at $0\le i<Q$. Set $r=j\bmod Q$ and $c=v_j\bmod Q$. Formula (2) at $L=y=0$ gives the low mask times a constant on each side of $c$. For $r\le D$ the low mask has period dividing $H$. For $r\ge Q-D$ it can be nonzero only when $(c-i)\bmod Q\ge Q-D$, hence only on the next $D$ positions cyclically after $c$.

Delete the circular intervals $[c_\ell-D,c_\ell+2D]$ modulo $Q$. On each remaining ordinary interval **the entire sum of covered terms is $H$-periodic**. This includes all the terms of date below $H$, covered or otherwise, since these have period dividing $H$ everywhere. There is no bound on the number of different residues or changes inside a deleted interval. This argument is why a separate bound on cumulative position error is needed. Small errors in successive block lengths may accumulate.

### Charging the remaining masks

Use the fixed-ratio bands and estimates of [Nim turn mismatch](NIM-TURN-MISMATCH.md#place-the-comparison-intervals), based on [prime mismatches](GILBREATH-LOG-MISMATCH.md). There are fixed $1<a<b$ and $q>b/a$ such that all sufficiently late bands $[a q^t,b q^t]$ contain a prime-label mismatch at dyadic shift $P_t\gg q^{(1-\delta)t}$ for each fixed small $\delta>0$. The threshold may depend on $\delta$. In the attained case use the corresponding estimate with $\delta=0$.

Keep whole bands below $Q$, starting late enough that $P_t\ge H$ and the gaps between consecutive bands exceed $4D+2$. Deletion loses at most $2J$ bands. The covered contribution agrees at both ends of every remaining mismatch. Thus a one-run of a term counted by $V$ must change there. A run of bits $l,\ldots,h-1$ tests a residue in $[2^h-2^l,2^h)$ modulo $d=2^h$. It has two transition residues and a witnessing period must exceed $P_t$. Hence each run is charged at most twice on bands ending below $d$. Its other charges satisfy
$$
                    (1-\delta)t-O(1)\le\log_q d\le t+O(1).
$$
In the attained case each run pays for $O(1)$ bands and there are $\gg_\eta\log Q$ available. This proves the first part of (7).

Unconditionally weight band $t$ by $1/t$, with initial threshold at least $1/\delta$. Each run can then bear total weight at most $-\log(1-\delta)+O(\delta)$ by the same two-transition count. For $D\le Q^{1-\eta}$ use the exponents $(1-\eta/2)\log_q Q\le t\le\log_q(Q/b)-1$ and take $\delta<\eta/4$. The weight tends to $-\log(1-\eta/2)>0$, including the deletion cost. For subpower $D$ start at $2(\log Q)^\gamma/\log q$ or the fixed threshold, whichever is greater, with $\delta<1/4$. The available weight is at least $(1-\gamma)\log\log Q-O_\delta(1)$. In both cases let $\delta$ decrease to zero **after** taking the lower limit in $Q$. This proves (6).

Finally take the [attained-edge rank theorem](GILBREATH-RANK-BANDS.md) at widths $Q^{1-\eta/2}\le B\le Q^{1-\eta/4}$. Its rectangles fit in $[0,Q)$ for large $Q$ and have arbitrarily large prescribed adjacent-XOR rank. Each deleted interval has length less than $B$, so at most $4J$ rows meet deleted pieces including wraps. Among other rows successive words agree when both are intact, since $H\mid B$. The adjacent-XOR rank cost of the covered part is at most $8J$. By (2) the remaining cost is at most $2M$. This proves the second part of (7).

**OPEN.** There is no proof here that consecutive-prime winners with low losses obey (5), or that departures from (5) cost a positive sibling. In particular (3) forces distinct departures on a hypothetical cheap prime winner. It does not charge those departures as integer payments. The [strip model](GILBREATH-TERNARY-STRIP.md) keeps this distinction in the reduction of general even failures to height two.
