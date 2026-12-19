# A nonbranching three eventually has to alternate

**PROVED on integer triangles.** Take an unpaid path at height 1 on an integer cut of maximum $M$. Count only moves for which the current cell has both neighbors in the cut. They form a prefix, since reaching either end permanently exhausts that side. A **split** means that both siblings are zero, so both possible children keep the marked height for free. In the [peak budget](../../../research/euler-gilbreath-peak-budget-four-lines.md) this is a strict peak with two equal outgoing heights. A line assignment must retag one of the two. The selected integer winner need not pay.

In **every** contiguous string of moves with both neighbors available and no splits, after discarding the first
$$
                   12(M+1)2^M
$$
moves, the rest alternate. Consequently a split-free route has that initial allowance, an alternating segment and a straight terminal segment once one side is exhausted. Either segment may be empty. In a completed free route at height $h$ one applies the result in the original support after division by $h$, justified by the [route gcd](GILBREATH-ROUTE-GCD.md).

The [period-three rule](GILBREATH-HOT-TURNS.md#a-run-forces-a-period-three-cut) gives the parity pattern on the alternating segment. What forces alternation is the limited number of payments available to an adjacent **larger** winner. We do not assume that every neighbor is small at the outset.

## The local choices and the first failed mask

Use $L$ for left expansion, reducing column by one, and $R$ for right expansion, keeping the column fixed. In a run of $b$ right moves followed by a free left move, let $m$ be the initial left neighbor in normalized units. The left neighbor evolves by $y\mapsto|y-1|$. After $b$ updates it must vanish. Thus
$$
      0\le m\le b,\qquad m\equiv b\pmod2.
$$
During the $b$ moves there are exactly $(b-m)/2$ splits and $(m-1)_+$ encounters with a larger rival. Reflect for a run of left moves. In particular if the previously rejected side offered a tie at the first move of this run, then $m=1$, the next reversal must come after an **odd** number of moves, and every other move after the first is a split. An immediate reversal uses the zero created by the rejected tie.

An $LL$ in a nonsplitting word requires a right neighbor **at least two** just before the pair. A zero would give a split before the first move, and a one would give a split before the second, since the right neighbor updates by absolute difference with one. The analogous statement holds for $RR$. This is the precise place where a run longer than one needs a larger rival.

## Exact deadlines for a larger rival

Restart at any cut on the word. Suppose the marked one is at $x_t$ at times $0\le t\le T$ and the cell at $x_T+1$ has height at least two. Follow the latter's actual larger parents, writing their columns $z_t$. They stay strictly to the right since they cannot meet the marked one or cross it. There can be at most $M-2$ positive payments on this rival.

If this rival pays nothing from time $a$ through $b$ (moves $a+1,\ldots,b$), its entire row-$a$ support consists of multiples of its height by route gcd. That interval cannot contain the one at $x_a$, hence $x_a<z_b$. Writing $L(a,T]$ for the number of left moves in the indicated marked suffix gives
$$
 x_T+L(a,T]=x_a<z_b\le x_T+1+T-b .
$$
Therefore when $L(a,T]>0$ the rival must pay by time $T-L(a,T]+1$. Restarting there gives disjoint intervals of **real** payments. In terms of remaining lengths this is
$$
    u_0=T,\qquad u_{i+1}=L(T-u_i,T]-1
$$
as long as the count is positive. Write $k$ for the number of updates. Then $k\le M-2$. The last suffix of length $u_k$ has no left moves. Interchange $L,R$ for a left rival.

## Imbalance records

Let imbalance be the number of $L$ moves minus the number of $R$ moves. Work in a nonsplitting word with both neighbors available. For $M=1$ there can be no consecutive equal moves. Suppose $M\ge2$.

A strict new positive prefix record of imbalance in any subword must end in $LL$ unless it occurs on the first letter. Indeed an ending $RL$ would have already attained the same value two dates earlier. The right rival above is therefore present at the cut just before the last two letters. Discard the two letters from the record and call the remaining length $v$. Every suffix of these $v$ letters has imbalance at least $-2$, by appending the two letters and using the record. The argument for negative records interchanges left and right.

Apply the deadline recurrence with $T=v$. Since $u_i\le2u_{i+1}+4$ and $u_k\le2$, we get $v+2\le6\cdot 2^k$. Hence all subwords have absolute imbalance at most $2^{M+1}$. This first estimate will be improved on successive suffixes.

Suppose all subwords of the current word have absolute imbalance at most $H\ge1$. Discard the first $12\cdot2^M$ letters. Consider a record as above on **any** subword of what remains, but apply deadlines starting from the beginning of the current word, before the discard. Thus $T\ge12\cdot2^M$ and $v$ is the length of the final record subword without its last two letters. We have
$$
 u_i\le2u_{i+1}+H+2,\qquad
 u_i\le2u_{i+1}+4\quad\text{if }u_i\le v .
$$
Take $j$ to be the first index with $u_j\le v$, using a sentinel $u_{k+1}=0$ if necessary. The first inequality remains valid from $u_k$ to the sentinel, since $u_k\le H$. Hence
$$
 T\le2^j(v+H+2),\qquad v+2\le12\cdot 2^{k-j}.
$$
For the second bound, if $j\le k$, then $u_j\le6\cdot 2^{k-j}-4$ by the record bound. At the crossing, the $v$-suffix has at least $(v-2)/2$ left moves and is contained in the preceding suffix $u_{j-1}$, so $v\le2u_j+4$. If $j=k+1$, the $v$-suffix has no left moves, giving $v\le2$ directly.

Multiplying the bounds and using $k\le M-2$ yields
$$
   12\cdot 2^M(v+2)\le T(v+2)\le 3\cdot 2^M(v+H+2).
$$
Every noninitial record therefore has length at most $H/3$. All subword imbalances on the trimmed word are bounded by $\max(1,H/2)$. Repeating the discard $M+1$ times reduces the initial $2^{M+1}$ bound to one. In particular no equal pair is left. This proves the assertion.

## What the actual primes would have to do

**PROVED using [the alternating-tail exclusion](GILBREATH-ALTERNATING-TAIL.md).** Consider sufficiently late first wall failures of height two from a source six. On the selected three let $k$ be its entrance date and $s$ the last earlier wall one. For any fixed $0<\epsilon<1$ and **every** $k\le r\le n^{1-\epsilon}$, write $3M$ for the maximum of the row-$r$ support of $X=A(s,n-s)$. Then either
$$
                      M>(1-\epsilon)\log_2 n
$$
or there is a strict peak on the selected three at or after $r$, with **both** free choices still inside the terminal support.

Indeed the entire row-$r$ support is divisible by three by route gcd. If there is no such peak and $M$ is small, then after at most $12(M+1)2^M=O(n^{1-\epsilon}\log n)$ more dates the path alternates up to a straight terminal tail. This gives the excluded structure after $n^{1-\epsilon/2}$ dates. The claim uses the maximum of the actual cut, not a replacement cut in the bounded model. The alternative remains necessary even if a fork happened earlier. It does not rule out a high cap or require that the selected child of a fork ever make a payment.

## Reproduction

**FINITE-EXACT illustration.** Run `python3 -B gilbreath_imbalance_records.py` here. For every word of the indicated length with values in $0,\ldots,M$ attaining $M$, the [checker](gilbreath_imbalance_records.py) starts at every one and takes forced free steps until reaching a boundary, death or a split. At each equal consecutive move it checks the larger rival and the presence of an actual positive payment in each deadline interval.

| Cap | Width | Forced steps | Equal consecutive pairs | Last possible equal pair ends at |
|---:|---:|---:|---:|---:|
|2|12|1,423,666|163,296|4|
|3|10|1,139,362|161,080|8|
|4|9|993,754|125,552|7|

The final column concerns only the indicated width. At cap two the bound four does hold at every width. A rival at height two cannot pay anything. Before a final $LL$ the entire preceding word must therefore be $R$ moves. Three $R$ moves would already violate the reflected condition. The cut $(1,2,1,0,0,2)$ from position 2 counted from zero attains $RRLL$.

## Sharp cutoff at cap three

**PROVED with a finite-exact step.** At normalized cap three every nonbranching word alternates after discarding its first eight moves. The last repeated pair can end at date nine. Up to reflection, the unique nine-move prefix attaining this is $RRLLLRRLL$. Its minimal surrounding cut, including the rejected neighbors, is
$$
          (a,3,0,1,2,1,0,0,3,0,3),\qquad a\in\{1,3\},
$$
started at index 5 from zero.

For any prefix $wLL$ there is at most one rival payment, so after the first deadline the remaining suffix contains no $L$. Thus the number of $L$ in $w$ is at most one plus the length of its trailing $R$-run. The analogous bound holds for $wRR$. No run can exceed three, so $w$ contains at most four $L$. In any word obeying these two inequalities the number of $R$ is at most the number of $L$ plus three. Indeed, through the last $RR$ this follows directly from the second inequality. Afterward each additional $R$ requires a separating $L$. With no $RR$ the bound is immediate. Hence $wLL$ has length at most thirteen.

At lengths nine through thirteen, ending in $LL$, the two inequalities leave respectively $9,4,0,0,0$ words. To check realizability start with a marked one flanked by two digits in $0,\ldots,3$. Keep exactly those with zero on the chosen side and positive value on the other. Each further test exposes one new top digit on the side of the previous expansion. Try all four values and repeat the comparison on the new bottom triple. The resulting cuts include every required neighbor because the three-site support gains exactly that one digit with each step. At length ten no word is realizable. At nine the two displayed cuts are all the witnesses.

**FINITE-EXACT.** Run `python3 -B gilbreath_cap_three_rival.py` to perform this [bounded search](gilbreath_cap_three_rival.py).

## Actual peak counts with a bounded entrance cap

**PROVED using the [filtered prime rank panel](GILBREATH-HOT-TURNS.md#permanent-prime-consequences) and the finite cutoff above.** At every $n\ge268\,599\,296$, consider a hypothetical first failure at two coming from a source six. Let $3M$ be the actual maximum on the support of the marked three **at its entrance**, and let $S$ count strict peaks on that three with both neighboring options in this support. Then

| $M$ at most | Actual strict peaks on the marked path at least |
|---:|---:|
| 1 | 2,724 |
| 2 | 908 |
| 3 | 544 |

The cited rank bound forces at least 2,731 positive payments and runs of consecutive unpaid odd turns combined. There are at most four payments. A height five, if reached, has at most one unpaid step. Otherwise the four supporting top gaps would all be $1\bmod5$ by the route gcd, since the first payment was one and the source was six. The five labels in arithmetic progression modulo five would include a multiple of five. A block containing five this early cannot contain a half-gap six, as is immediate from the primes through seventeen. Hence at least 2,726 runs of unpaid turns occur at three.

Read the free moves from entrance through the last earlier wall one. Inside the prefix with both sides still available, break at the $S$ split moves. In each of the at most $S+1$ remaining factors the equality indicators of consecutive letters have at most $K=0,2,4$ runs of ones for $M=1,2,3$ respectively. Indeed equal letters can end only through dates $1,4,9$ in the factor. Equality runs touching a split move number at most $S$, since one split touches only two consecutive adjacency slots. The move exhausting one side must reverse to begin any remaining free tail. That tail is straight, so at most one extra equality block occurs, including comparison with the direction of the final unit payment. Runs of turns number at most one more than runs of equalities. Thus
$$
               2726\le K(S+1)+S+2.
$$
These are genuine choices on the same winner. Each gives a required split in the [line-marking problem](../../../research/euler-gilbreath-peak-budget-four-lines.md), but the marked path can keep its height and the other child can change its line.
