# A second payment on the same ancestry

**PROVED.** On any nonnegative integer cut take a maximal interval of entries divisible by six. At depth $T$ take a word in $\{1,4\}$ and count the four-runs supplied by **any of the sixes in this same interval**, following actual larger parents. The count is
$$
                            O(\log^2(T+2)).
$$
No assumption on the heights elsewhere is required. The common interval is important. Even distinct starting sixes can have only two first exits between them. The two-payment history $6\to5\to4$ is the new case beyond the [one-payment bound](GILBREATH-EXIT-MERGERS.md).

**Prime consequence.** Use the consecutive odd-prime half-gap triangle from 3. Suppose a target of height at least two at depth at least 268,599,296 and column $0\le x\le16,384$ has a positive stage in $\{1,4\}$ at time $T\le84,000,000$ ending at three. If the selected four's actual top source supplies a four in every run, that source has height at least **nine**. The selected winner loses at least **six** units through arrival at three. This conclusion holds even if its earlier odd stages are long. The limit on $T$ is on the start of this stage, with no upper limit on the final depth.

## Two clocks for one exit

Paths from six to four lose two in total. All paths paying two in one step together supply at most one run. Their whole supporting words on the cut are even by the [route gcd identity](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes). Those words meet the common even interval, which fills any space between them. Hence every site between their terminal positions is even.

All remaining paths pay one twice. The first payment creates a five. By the [exit rule](GILBREATH-EXIT-MERGERS.md#two-exits-and-a-doubling-condition) this happens on one of the two boundary rays of the interval of multiples of six. Treat the left ray, reflecting for the other. Translate its column to zero. At the first payment the parents at columns zero and one are **one and six**, respectively. Age means the remaining time until row $T$.

Choose one representative per run being counted on this ray. Write $A$ for the age at the first payment and $u$ for the age at the second. Thus $0\le u<A$. Between the payments the five is unchanged. If its last unpaid position has column $-m$, it has moved $m$ steps left and stayed in place $n$ steps, with
$$
                    m+n=A-u-1.
$$
By the route gcd identity its entire supporting interval $[-m,n]$ on the first payment row is divisible by five. Its final four is at column $-x$ with $m\le x\le m+u+1\le A$.

### Two different ages force a separation

Let $A<B$ be two first-payment ages on this ray. Use subscripts for the data of one representative at each age. Then
$$
             m_B\ge A+1-u_B,\qquad
             B-A\ge \min(m_A,m_B)+2 .                                \tag{1}
$$
To prove the first inequality put $d=B-A$. At $d-1$ steps from the earlier five (age $B$), column zero contains the **one** that is about to be paid at age $A$. Thus $n_B<d-1$, else that one would be divisible by five. Substitute for $n_B$.

For the second inequality suppose both $m_A,m_B\ge d-1$. On the earlier row the $d$ entries from $1-d$ through zero are divisible by five. Thus at $d-1$ steps later the entry at $1-d$ is divisible by five. On the later payment row all entries from $1-d$ through zero are again divisible by five. The adjacent differences giving this second interval force the whole preceding interval from $1-d$ through one to be constant modulo five. This would make the one at zero divisible by five, a contradiction. The argument includes $d=1$.

This is the arithmetic reason the two supporting triangles cannot simply overlap. It uses a specified nonzero sibling. The same proof applies to any first transition $H\to h$ with $h\nmid H$ followed by a single further payment, for paths beginning in one interval of multiples of $H$.

## Counting the runs of one ray

Keep a parameter $b>1$. If $bu\ge A$, call the representative early. For early representatives at $x<y$ the [intervening odd site test](GILBREATH-EXIT-MERGERS.md#the-low-bit-of-the-intervening-run) gives
$$
                         y\ge x+\lfloor x/b\rfloor+2.
$$
Indeed if both last payments had age at least $y-x-1$, the two supporting intervals at that age would abut and be even, excluding any intervening one. Both ages are at least $x/b$. The number of early representatives is at most $N_b(T)$, the number of terms at most $T$ in the equality recursion starting at zero. This is $O_b(\log(T+2))$.

For the other representatives choose one for each distinct first-payment age and order these ages increasingly. For three successive ages $A<B<C$, (1) gives
$$
 C-B\ge\min(m_B,m_C)+2\ge A+3-\max(u_B,u_C)> A+3-C/b.
$$
Thus $(1+1/b)C>A+B$. Define $f_0=f_1=1$, $f_{i+2}=b(f_i+f_{i+1})/(b+1)$. The age $i$ places back from the largest, counting from zero, is at most $T/f_i$. Indeed starting with that age, the next age is at least as large and the forward lower bounds multiply by the $f$ sequence. This grows geometrically since $b>1$.

Each age on a ray gives only **one** five, regardless of the original six. It has one payment left, so the one-payment bound applies to its whole group. Put
$$
 C_1(t)=\max(1,2\lfloor\log_2(t+1)\rfloor),\qquad
 S_b(T)=\sum_{i:f_i\le T} C_1(\lfloor T/f_i\rfloor).
$$
This is $O_b(\log^2(T+2))$. Thus both rays and the single-payment case together supply at most $1+2(S_b(T)+N_b(T))$ runs. This estimate counts different **runs**, not the width of a solid run. No independence of ancestors was used.

## Two payments at arbitrary heights

**PROVED.** Let $e\ge2$ be even. On an arbitrary nonnegative cut fix a height $H\ge e$ and one interval of multiples of $H$. In a later interval of $e$'s and odd entries, count runs of $e$ reached from sites of height $H$ in that earlier interval by paths with **at most two positive payments**. The bound
$$
                         C_1(T)+4(S_b(T)+N_b(T))                     \tag{2}
$$
is uniform in **both** heights and the number of sources in the interval. Enlarge the earlier interval to its maximal such core. The one-payment proof charges at most $C_1(T)$ runs in all for paths paying at most once, since the two exit rays are the same for every source in the core. The unpaid case $H=e$ needs only one run.

For two payments write $H\to h\to e$ with both drops strict. On each first exit ray let $w$ denote the single outside entry on the initial cut. The sibling at the first exit is congruent to $\pm w\bmod H$, by folding against multiples of $H$. Its value is $H-h$ strictly between zero and $H$. There are therefore **at most two choices of $h$ per ray**. This is the same residue information as the [prime exit quotient](../../../research/gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md), used here on a general cut.

If $h\nmid H$, then $h\nmid H-h$. Both contradictions in (1) work with $h$ in place of five and the known sibling $H-h$ in place of one. The counting proof for this ray and $h$ goes through unchanged, using that the final height is even with odd sites separating its runs.

If $h\mid H$, every height and payment up to just before the final drop is divisible by $h$. By the route gcd identity that entire earlier support lies inside the **original** maximal interval of multiples of $h$ containing the $H$ core. The final payment exits this fixed interval since $0<e<h$. The two-ray doubling proof thus gives $C_1(T)$ runs for this group too, regardless of when the $H\to h$ payments occurred. This is at most $S_b(T)$ when two payments are possible. Summing proves (2).

Consequently for one representative per run, even if their paths merge, at least the run count divided by (2), rounded up, distinct cells occur at the **third-to-last positive payment**, substituting the original source for paths with fewer than three payments. Each fixed cell has at most two payments left on the paths assigned to it, and the bound increases with the remaining time. Only total losses between fixed heights transfer to every path from the same source. The count of payment dates need not transfer.

## From an eight on the prime row

An eight cannot have a neighboring two by the [modulo-three restriction](GILBREATH-LOW-ORIGIN-RUNS.md#1-the-residue-restriction-and-the-separation-clock). These local tests are above prime 3, since the first ten half-gaps have no eight. Its children reaching four must be seven, five or four. A seven comes from $(8,1)$ in either order and cannot have a zero immediately beside it, since both adjacent eights and adjacent ones are forbidden. At row two all descendants still capable of reaching four therefore have height four, five or six.

At most three row-two positions are possible. All sixes among them belong to one interval divisible by six. Indeed a six requires a child seven. If both extreme positions are sixes, both first children were seven and their middle difference is zero. Thus we can count all the sixes together, at most two additional fives by the one-payment bound each, and any fours by one run each. With no sixes the trivial bound $3C_1(T)$ suffices. For $T\ge2$ the common upper bound is
$$
                    1+2(S_b(T)+N_b(T))+2C_1(T).
$$
Here $T$ overestimates the remaining time. At $b=12$ and $T=84,000,000$ the three inputs $S_b,N_b,C_1$ are $1160,191,52$, giving **2,807**. All functions are nondecreasing. At smaller $T<2$ the speed limit suffices.

Apply [switch rank (1)](GILBREATH-SWITCH-RANK.md) with cutoff equal to the **actual** $T$. All earlier stages disappear. Later stages after the three can end only at two. The designated stage thus has at least
$$
 \left\lceil\frac{16384-\lfloor(T+1)/16384\rfloor-4}{4}\right\rceil
 \ \ge\ 2814
$$
four-runs, using at most two switches per run. This excludes an eight supplying all runs, and the [two exceptional depths](GILBREATH-LOW-ORIGIN-RUNS.md) exclude every smaller source. The loss $g_s-3$ belongs to the actual selected winner when its own source is the common source. With unrelated sources there is no such transfer.

## Exact probes and boundary

**FINITE-EXACT.** Run `python3 -B gilbreath_double_exit.py` here. The [checker](gilbreath_double_exit.py) computes the constants by rational arithmetic. It traces all words over $\{0,1,6\}$ of lengths 3 through 9 and 4,000 seeded words with a divisible core and unrestricted sampled flanks from 0 through 9. Across 33,511 words it finds 93,341 two-payment paths, 381 comparisons at different ages on the same ray including 155 equalities in the second inequality of (1). Of these comparisons 93 are in separate runs of one $\{1,4\}$ block.

A further test uses $(2,1^{16},(6,0)^6,0,6,6,6)$, with powers denoting repetition. At time 17 there are three late groups on a single ray with first ages $1,4,16$. The output has zeros and twos between some of them. This tests the recurrence but does not attain three runs in one eligible block.

For (2) the script also uses 500 seeded words per $H=6,\ldots,24$ with eleven core letters from $\{0,H,2H\}$, a nonmultiple on each side and five more flank letters per side from $0,\ldots,2H-1$. It traces two-payment histories ending at positive even heights. There are 3,153 divisor cases, 28,189 nondivisor cases and 5,737 comparisons of distinct first ages in a common nondivisor group. Both complementary intermediate heights occur together on 2,004 rays among the nondivisor groups.

**OPEN.** The two-exit estimate works at all depths. The fixed prime panel ceases to give the needed comparison for unrestricted stage start times. Additional payments may also create new boundaries after the first two. A uniform control of those later exits, or an independent bound on stage length, would be needed for a general wall argument.
