# What the prime mismatches actually charge on any winner path

The [delayed interpolation theorem](GILBREATH-TURN-RANK.md) assigns a bit $a_j$ to each internal step of a backward path through $n$ prime half-gaps. It records the parity of the skipped sibling on a straight step and of the retained sibling on a turn. Let
$$
 w(j)=\tfrac12\operatorname{popcount}(j\mathbin{\mathrm{XOR}}2j),
 \qquad W=\sum_{j=1}^{n-1} a_j w(j).
$$
Thus $w(j)$ counts the maximal runs of consecutive ones in the binary expansion of the **row index** $j$, with a zero placed at each end. This uses the Nim sum of a row index with its double. The word $7=111_2$ costs one, $39=100111_2$ and $61=111101_2$ cost two each. They have quite different ordinary Hamming weights. Those examples calibrate this statistic. The [spacing-seven drop](KNIGHT-RANK-SEVEN.md) and the [61 doubling cycles](DECIMAL-61.md) have separate proofs.

**PROVED.** On actual odd-prime ranks, uniformly over every path, including every integer winner,
$$
 \frac{W}{\log\log n}\longrightarrow\infty
 \quad\text{if}\quad
 0\le x\le\exp((\log n)^\gamma),\quad 0<\gamma<1\text{ fixed}.
$$
**CONDITIONAL.** If the supremum of real parts of nontrivial zeros of $L(s,\chi_4)$ is attained, then for each fixed $0<\eta<1$,
$$
 W\gg_\eta \log n \qquad(0\le x\le n^{1-\eta}).
$$
Both statements tolerate erasures in the following sense. For labels changed at $E$ ranks before generating gap bits, the same conclusions hold for $W+E$ with $W$ evaluated on the changed word.

## Each run is one periodic interval with two ends

On the absolute interior ranks $x+1,\ldots,x+n-1$ the interpolation is a constant XOR one term per $a_j=1$. Each term tests for $j$ as a submask of $A+i$ or $A-i$ at absolute rank $i$. A run in $j$ with set bits $a,\ldots,b-1$ contributes the gate
$$
 (A\pm i)\bmod 2^b\ \in [2^b-2^a,2^b).
$$
The test is the AND of its gates. Each has exactly two transition residues modulo $2^b$, independent of the length of the run.

Suppose two signs at distance $P$ differ, $P$ dyadic, inside a rank interval $I$ in this interior. If neither sign has been changed, at least one gate of a contributing term differs there. Its period $d=2^b$ must exceed $P$, and it has a transition inside the comparison interval. If starting from a **gap** mismatch, the gap bit is the XOR of two consecutive prime labels, so one of the two endpoint comparisons supplies just such a sign mismatch. A gate with $d$ longer than a whole prefix of ranks can explain mismatches in at most two disjoint subintervals of that prefix, by its two transition residues. This last restriction is lost if one only counts active high digits.

## Place the comparison intervals

By the [unconditional fixed-ratio mismatch theorem](GILBREATH-LOG-MISMATCH.md) and prime counting, there are fixed constants $1<u<v$ and an integer $q>v/u$ so that the disjoint rank bands
$$
 I_s=[u q^s,v q^s]
$$
each contain a gap mismatch, all endpoints inside, at a dyadic distance $P_s\gg q^{(1-\delta)s}$, for every fixed $0<\delta<1/2$ and all sufficiently large $s$ depending on $\delta$. Indeed take the physical prime cutoff $X=2q^s\log(q^s)$, choose $u<2$ and $v$ greater than twice the fixed physical ratio, and use the largest dyadic up to $q^{(1-\delta)s}$. Under the [attained-edge hypothesis](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md), choose the constants for that theorem and take $P_s\gg q^s$ instead.

Use only bands fully inside the common interior. Charge each band to a changed label there or to one gate witnessing its mismatch. A gate of period $d$ gets at most two charges with $v q^s<d$, since all such bands lie in the prefix of length $d$. Its other charges satisfy
$$
 (1-\delta)s-O(1)\le\log_q d\le s+O(1).
$$

In the attained case put $\delta=0$ in this last estimate. Every gate receives $O(1)$ charges. There are $\gg_\eta\log n$ bands even for the largest indicated $x$. This gives the conditional logarithm.

Unconditionally weight each band by $1/s$ and start at $s\ge s_0(\delta)$ sufficiently large. With $h=\log_q d$, the last display restricts $s$ to $[h-O(1),(h+O(1))/(1-\delta)]$. The total harmonic weight there is at most $-\log(1-\delta)+O(1/s_0)$. The two earlier charges have weight at most $2/s_0$. The constants are independent of $\delta$ since the band ratio and dyadic rounding cost are fixed. An edit is used at most once. Take $s_0\ge1/\delta$ and large enough for the input theorem. The available bands have total weight at least $(1-\gamma)\log\log n-O_\delta(1)$, by taking $s$ from just beyond $\max(s_0,(\log n)^\gamma/\log q)$ through $\log_q(n/v)-1$. Thus the liminf of $(W+E)/\log\log n$ is at least a positive constant times $(1-\gamma)/\delta$. Send $\delta$ to zero.

## The exact missing conversion

For a positive winner write $m_j$ for the nonnegative integer payment at step $j$. Let $Z$ be the indices of turns at odd active height with zero sibling. Then
$$
 W\ \le\ \sum_j w(j)m_j+\sum_{j\in Z}w(j).
$$
The pointwise inequality holds because a selected straight step costs an odd payment, while a selected turn with zero payment must have odd active height. Thus if the contributing rows have at most $r$ binary runs, the total integer payment plus $|Z|$ is at least $W/r$. In particular the conditional logarithm really is an integer loss bound on paths with bounded runs per contributing index and $o(\log n)$ unpaid turns.

**OPEN.** A long binary mask can have many separate runs. An odd winner can turn next to zero. Neither phenomenon is removed by knowing every tour bit. On arbitrary binary tapes one may choose a single contributing row $j$ with alternating binary digits using the dual basis, or prescribe an alternating zero-payment path as in the interpolation theorem. A proof of $x\ge3t$ would need to use more arithmetic, compare the loss with the actual source height, and cover starts of linear size as well.

## One real cone and its three lifts

**FINITE-EXACT.** At $x=1200,t=401$ the [four winners with identical parity boards](WINNER-BOARD-TOLLS.md) give the following bills. $H$ counts odd skips, $T_o$ turns at odd cells, $J$ their intersection, $|Z|$ the unpaid odd turns, and $C$ the number of selected internal indices.

| Input | Total payment | $H$ | $T_o$ | $J$ | $\#Z$ | $C$ | $W$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Consecutive odd primes | 9 | 3 | 183 | 1 | 182 | 184 | 462 |
| Wheel 3 | 21 | 1 | 186 | 1 | 185 | 185 | 463 |
| Wheel 15 | 99 | 1 | 186 | 1 | 185 | 185 | 463 |
| Wheel 105 | 789 | 1 | 186 | 1 | 185 | 185 | 463 |

Run **python3 -B gilbreath_turns.py** here. The [checker](gilbreath_turns.py) follows strict integer winners and verifies the resulting interpolation on all four words. Even on the actual tape, 182 out of 184 selected indices are turns with zero payment. The real apex is one. The relevant open issue concerns survival **above** one.
