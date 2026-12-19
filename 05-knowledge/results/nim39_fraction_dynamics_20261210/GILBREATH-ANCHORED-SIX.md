# Source six survives an anchored wheel and many separated turns

**PROVED for synthetic tapes, with a FINITE-EXACT transition certificate.** Start the labels at $3,5,7,11$, then require every later label to be coprime to $210$. In the [earlier anchored wheel](GILBREATH-RETIMED-WHEEL.md) the selected top gap could be large. Here the actual winning half-gap is **six** and all four nonzero payments are one. The new choices are to put the spaced marks one row deeper and to arrange equal pairs in the compressed word. A special inverse at the selected pair reaches the six without disturbing the rest of the construction.

Take $m\ge3$, $S=2^m-1$ and any dyadic $Q\ge32$. There are at least $2^{2^{m-2}-2}$ distinct positive integer tapes $g_0,\ldots,g_n$ with $n=(S+3)Q+3$ and $g_i\le24$ such that the labels $p_{i+1}=p_i+2g_i$ satisfy the conditions above. Write $D$ for adjacent absolute difference. The wall $(D^tg)_0$ is binary until its first failure, a two at $n$. Its last earlier one is at $s=(S+1)Q+2$. The actual larger-parent path has exactly four positive payments, all unit, at dates
$$
             1,\qquad 2,\qquad Q+3,\qquad (S+1)Q+3.
$$
Its successive strict heights are $6,5,4,3,2$ and the sum of the binary one-run counts of these dates is six. Almost every word of the displayed family as $m\to\infty$ has $\gg S$ unpaid changes of direction **on this three**, spaced by at least $Q$ steps. For each fixed $\alpha<1$, removing any fixed number of windows of length $\lceil n^\alpha\rceil$ still leaves $\gg S$ such turns, even after discarding the first $\lceil n^\alpha\rceil$ steps. In particular this family passes the separated-turn conclusion of [three windows](GILBREATH-THREE-WINDOWS.md) with room to spare, with entrance depth $Q+3$ free to grow.

This does not supply consecutive primes. In fact the construction diverges from the actual labels at the very next step after $11$. The row-three sparsity is another strong arithmetic obstruction, as discussed below.

## Which of the two fours actually wins?

Put $R=2^{m-2}-1$. Choose $R$ bits $b_j$, $0\le j<R$, with even sum. Start a binary word $c_0,\ldots,c_S$ at zero everywhere and set
$$
 c_0=c_{S-1}=c_S=1,\qquad c_{4j+2}=c_{4j+4}=b_j .
$$
Use the submask sum $z_i=\bigoplus_{a\subseteq_{\rm bit} i}c_a$ so that $\Delta^i z_0=c_i$ for binary differencing $\Delta$. All odd coefficients except the last vanish. Hence $z_{2i}=z_{2i+1}$ up to but excluding the last pair. The last two bits are $0,1$ since $S-1$ reads all even indices, with an even number of ones, and $S$ reads everything.

Take the compressed tape
$$
                 w=(0,1,2,1+3z_0,\ldots,1+3z_S).
$$
First omit the leading zero. As in the [two-column construction](GILBREATH-RETIMED-SIX.md), after one fold the first two entries are $(1,2)$. At time $t\ge1$ the next entry is $3c_t$. A zero leaves $(1,2)$ unchanged, and the three inputs $101$ take it to $(1,1)$, then $(0,1)$, then $(1,2)$. Thus the inputs through $S-2$ return this pair, with exactly $\sum b_j$ wall zeros through that time. The final two ones give $(1,1,3)$, then $(0,2)$, then the singleton two. The wall through time $S+1$ has $S+1-\sum b_j$ ones, an even number.

Restore the leading zero. Its column accumulates the XOR of that binary wall until time $S+2$, then compares with two. Thus the full compressed wall ends $1,0,0,2$ at times $S,\ldots,S+3$ and is safe earlier. The winner passes through the three at time $S$ in column three. The final unit charge is at $S+1$. From time one to $S$ the suffix evolves on $\{0,3\}$ with no further loss until that charge. The winning mark of $w$ must be a four, paying one at the first fold. It is not the very last mark. Indeed $\Delta^{S-1}z_0=c_{S-1}=1$, so the three at $S$ uses its left parent, whose support misses the last bit. This identifies a particular four in one of the **equal pairs**. We allow either member of the pair to win.

Set $D^3g$ to zero except for $w_j$ at positions $jQ$. The [dyadic spike identity](GILBREATH-MERGED-SPIKE.md) gives one compressed fold after $Q$ steps, with the same spacing. Every winning direction repeats $Q$ times and any charge occurs only on the last repeat. Between folds the leftmost value persists. This gives the claimed times and wall after row three. It remains to lift the marks, with the specified winning four, to admissible labels.

## A finite inverse that targets this one comparison

Put $v=Dg$, $y=Dv$. At $3,5,7,11$ the initial data are $g=(1,1,2)$, $v=(0,1)$ and $y_0=1$, giving safe wall values $1,0,1$. From state $(p,g,v)$, the last label modulo $105$, last half-gap and last first difference, read a prescribed next $y$ by
$$
              v'=v\pm y,\qquad g'=g\pm v',\qquad p'=p+2g'\pmod{105}.
$$
Require $v'\ge0$, $1\le g'\le24$ and $p'$ a unit. All labels are odd. A digit $0,1,2,3$ directs these signs with bit one indicating subtraction in the first update and bit zero indicating subtraction in the second.

Following $y_0$ use constant blocks of $Q$ entries each. For marks $0,1,2$ the blocks are $1,2,0$. For each equal pair $a,a$ use $a,0$. For the final $1,4$ use a full block of ones then just a single five. This gives precisely the required $Dy$. The blocks of zeroes between pairs let us steer separately to and from the winning comparison.

The [finite certificate](gilbreath_anchored_six.py) contains the digits of all paths in the following table. The named states are
$$
\begin{array}{lll}
 X=(11,2,1),&P=(8,8,5),&A=(11,14,1),\\
 B=(2,2,1),&C=(11,6,1),&U=(13,1,5),\\
 F=(41,6,1),&E=(47,2,1),&V=(1,6,3).
\end{array}
$$

| Input $y$ | Paths of length 32 | Shorter paths |
|---:|---|---|
|0|$A\to A,B,C$ and $E\to E,A,B$| |
|1|$X\to P$, $P\to P$, $A\to A,V$| |
|2|$P\to P,A$| |
|4|$B\to B,A$ and $U\to U$|$C\to U$ in 1, $U\to A$ in 31, $B\to F$ in 30, $F\to E$ in 2|
|5| |$V\to(29,14,8)$ in 1|

The certificate is a finite list of **witnesses**. Verifying each digit's three updates, inequalities and coprimality suffices. No search completeness is required.

Use $X\to P$ on the first block, then $P\to A$ on the second, padding at $P$ on either input. In a zero block route from $A$ or $E$ to $A$ before a one block, or $B$ before an ordinary four block. Ones return $A$ to $A$ except for the final block, which ends at $V$. Ordinary fours take $B$ to $A$. Pad by repeating a 32-step loop at the start of each of these blocks.

* When the **first** four of the selected pair wins, instead route $A$ to $C$ in the preceding zero block. Take $C\to U$ and $U\to A$, padding at $U$. The first transition takes gap six to gap one, with $v$ changing from one to five. This is exactly the $0\to4$ boundary in $y$.
* When the **second** four wins, start normally at $B$, pad there, then take $B\to F\to E$. The last two steps read $(41,6,1)\to(43,1,5)\to(47,2,1)$. Now $v$ changes from five to one just as the four block ends, before the $4\to0$ boundary in $y$. Use the next zero block to return to the ordinary construction.

There is only one selected pair. Thus before it the zero block starts at $A$, and after it no route from $E$ to $C$ is needed. In both cases the selected comparison on row three has parents four and zero, the four has parents five and one, and the five has parents six and one. This proves the source and payment assertions for the actual path. The prescribed marks recover $z$ and then $c$, giving distinct tapes.

## Many turns and a prime obstruction

The backward directions on the three from time $S$ through time one in the compressed suffix determine the entire first binary difference row. At each backward step the ordered parents are fixed by the direction, and one known parent together with the full XOR row recovers the preceding row by propagation to both sides. Since $z_0=1$, the bits $b_j$ are recovered too. Thus words with at most $S/100$ changes have count at most $2\sum_{i\le S/100}\binom{S-2}i\le 2^{(0.081+o(1))S}$, negligible compared with $2^{R-1}$. Expansion gives the stated spacing. Each deleted window removes at most $1+\lceil n^\alpha\rceil/Q=o(S)$ turns.

The small wheel leaves out almost all of the arithmetic. For instance by the [prime tuple sieve](GILBREATH-RARE-CUTS.md#counting-the-free-cuts) applied to each of the 24 possible gaps, only $o(N)$ of the first $N$ true prime half-gaps are at most 24. Even if the ceiling were removed, only $o(N)$ actual row-three entries vanish. To see this, discard windows with some half-gap above $H=(\log N)^{5/4}$, costing $O(N\log N/H)$ by telescoping consecutive prime gaps. Given the first three gaps, folding the fourth through three absolute differences to zero allows at most eight choices. The $O(H^3)$ five-prime tuples therefore have total count $O(N\log N\,H^3(\log\log N/\log N)^5)=o(N)$ by the same sieve, ignoring the negligible initial starts below $\sqrt{N\log N}$. The new family has at most $1/Q+O(1/n)$ of that row nonzero. This rules out the full realization on primes. Forcing a charge on one exceptional winner without assuming the rest of its row is sparse remains **OPEN**.

**FINITE-EXACT reproduction.** Run `python3 -B gilbreath_anchored_six.py` in this directory. Besides checking all 20 transition words, it traces every lifted wall and winning path at $Q=32$ for $m=3,4,5$ (1, 4, 64 words). The second member wins in 1, 2, 30 cases respectively. Two seeded tests with $(m,Q)=(4,128),(6,64)$ also exercise the padding.

## A local witness on actual consecutive primes

**FINITE-EXACT.** On the prime interval $[225535619,225535801]$ the half-gaps are
$$
              (1,3,11,10,5,6,1,5,13,6,20,10).
$$
The last cell on the local wall is a two. Its actual source is $225535679\to225535691$. The path pays one exactly at $1,2,3,11$. Writing one for the larger parent lying on the right, the forward list of parent choices is $01010010011$. At dates $4,6,7,9$ the path changes direction between that step and the next, with height three and skipped parent zero. This realizes three turns at $4,6,9$ with separation at least two. The checker uses trial division on every odd integer of this interval and traces the full comparison triangle.

The local wall is $(1,2,6,1,2,1,2,2,2,1,1,2)$. It starts at one and ends with a one-to-two comparison, yet it already failed at step one. Consecutiveness on the local support alone allows these turns for a short plateau. The anchored synthetic example supplies earlier safety but loses primality.

## Five free turns with the entire earlier local wall safe

**FINITE-EXACT on consecutive primes.** There is a stronger test of the proposed three-turn obstruction. Rebase at the first prime of each of these intervals. Every earlier local wall entry is binary. Both selected paths pay two at date 1, one at 2 and one at 9. On both, six consecutive free steps intervene between the arrival at three and the payment that leaves it. The same checker uses trial division throughout each interval.

| Inclusive prime interval | First wall through its first two | Parent choices | Free turns at three |
|---|---|---|---|
| 1,695,352,277 to 1,695,352,429 | 1101001110002 | 100001001111 | 5, 6, 8 |
| 12,275,021,747 to 12,275,021,833 | 11101101102 | 1001010011 | 3, 4, 5, 6, 8 |

The second half-gap word is $(1,2,4,3,2,6,7,8,4,5,1)$. Its winner starts with the gap from 12,275,021,771 to 12,275,021,783. The last turn at date 8 compares the directions at dates 8 and 9. Even demanding that **both steps** be free leaves four turns in this example.

Count the omitted odd numbers coprime to three in the winning support as in the [nine free extensions](../../../research/gilbreath-nine-unpaid-prime-steps-and-zsigmondy-innovation.md). From dates 2 through 8 the respective counts are
$$
 (7,11,16,22,23,31,37),\qquad(7,11,12,14,16,18,18).
$$
Thus even ordering the two histories by the number of new holes reverses their order by free turns. Local safety and a source of six put additional restrictions on the nine-step question. These examples start at much larger primes than 3 and the entrance is at date 2. The actual prime-3 problem forces a growing entrance date. No first-occurrence or maximality claim is intended.
