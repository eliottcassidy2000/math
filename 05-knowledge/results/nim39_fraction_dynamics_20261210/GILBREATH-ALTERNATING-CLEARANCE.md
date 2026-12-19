# Long alternation clears both sides of the winner

**PROVED on integer triangles.** Take a free alternating path of length $T$ at height one, starting in a nonnegative integer row of maximum $M$. At the end, either neighbor, if present, has value at most one once $T\ge12M$. More generally **all** sites at distance at most $d$ on either side have values at most one when
$$
                          T>12M+21d^2.                         \tag{1}
$$
Only the bases of the tested cells and of the path need to be present and bounded. For a path at height $h$ apply this after division by $h$ if those entries are multiples of $h$. In particular the criterion applies inside the terminal support of a three after its entrance.

The [alternating-tail exclusion](GILBREATH-ALTERNATING-TAIL.md) used a period-three filter to detect where an alternating path must break. Here the same phase controls the **integer** values available at a break. After a long enough alternation, the first two successive steps in the same direction must involve an actual free choice if there is still room on both sides. Either the unchosen neighbor before the pair is zero, or it is one and becomes zero after the first move.

## Four steps at a time

Use forward difference rows, write $x_b$ for the marked column at date $b$, and assume the neighbor of interest is on the right. Every row $a$ in the cone of the final marked site, on the interval
$$
                    I_a=[x_T,x_T+T-a],
$$
has parity given by a phase of $011$ repeated. This is the [period-three cut](GILBREATH-HOT-TURNS.md#a-run-forces-a-period-three-cut). For the last step, extend the direction *formally* by its opposite when counting turns. Equivalently, the first two bits are the marked one and the zero on the first expansion side. Each new end bit is uniquely forced by its zero sibling, and the repeating phase realizes all the steps. There is no assertion here that those integer entries are bounded by one.

Suppose at time $b\ge4$ a cell of value $H\ge2$ is at $z=x_b+l$, $l\ge1$, and $z$ is in $I_b$ or just one site to its right. Go back to $a=b-4$. Then $x_a=x_b+2$. There are two cases.

* If the actual larger-parent path from this cell paid at least once in the four steps, take its ancestor. This raises $H$ by at least one. The distance from the marked path increases by at most two and stays positive since the two paths cannot meet or cross.
* Otherwise its **whole** cut $[z,z+4]$ on row $a$ consists of multiples of $H$ by [route gcd](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes). The first two sites $z,z+1$ lie in $I_a$, so at least one is odd. Choose the first nonzero site. Its value is at least $H$. The marked one cannot be inside the cut, and $x_a<z+4$, so $x_a<z$. The new distance is positive and at most $l-1$.

Both operations keep the cell in $I_a$ or one beyond. In the second we may have **changed the ancestry**. This proves a height bound and makes no cumulative claim about payments by one rival.

If we begin at date $b$ at distance $l$ and iterate, at most $M-H$ of the $\lfloor b/4\rfloor$ blocks can use the first case. The final distance is at least one, so
$$
             \lfloor b/4\rfloor\le l-1+3(M-H).                  \tag{2}
$$
At $b=T,l=1$ this proves the first assertion. Reflection handles the left side.

## Further columns

Start with an offending site of value at least two at distance $d$ on the right at time $T$. Use distance $i$ from the **right boundary** of $I_b$ while following this rival back to the first boundary hit or the starting row. Backwards $i$ stays constant or decreases by one. Let $E$ be the number of exterior steps, $H$ the resulting ancestor height, and $P$ the least power of two at least $d$.

The boundary bit $y_0(b)$ has period three with two ones per period, since taking an XOR difference shifts the phase and the right boundary moves left. Exterior bits satisfy
$$
                 y_i(b+1)=y_i(b)+y_{i-1}(b)\pmod2,\quad i\ge1.
$$
For $0\le i<d$ each is the sum of a period-three word of weight two and a word of period dividing $P$. Indeed $1+S$ permutes the three nonzero even-weight period-three words. Subtract a tower of such solutions starting at $y_0$. The residual in column $i$ is killed by $(1+S)^i$, hence by $(1+S)^P=1+S^P$. One may extend the right wing formally at the end of a finite test. All entries used have bases in the given rows.

On a stretch with constant $i\ge1$ the actual paid sibling has parity $y_{i-1}$. Among any $3P$ consecutive dates it is one at least $P$ times, by coprimality. There are at most $d$ constant stretches and at most $d$ changing steps. Their total length obeys
$$
                     E\le 3(H-2)+3Pd+d.                        \tag{3}
$$
This is the [straight-wing calculation](GILBREATH-STRAIGHT-WING.md#larger-neighbors-have-limited-time) with a moving period-three boundary. It gives a constant fraction of payments on long stretches.

If no boundary hit occurs, $T=E$ suffices. Otherwise at $b=T-E$ the distance to the marked path is at most $\lceil E/2\rceil$ by alternation. It is positive because the rival is larger. Apply (2) to get
$$
 T\le 3E+1+12(M-H)\le 12(M-2)+9Pd+3d+1\le 12M+21d^2 .
$$
This proves (1). In particular all **available** continuations over the next $d$ steps that use only those sites compare against literal zeroes or ones as long as the one survives. In this region a failed zero condition is an actual tie. No large hidden even value can have the same bit.

## Many separate payments if the three never gets a choice

**PROVED with the prime inputs of [phase boxes](GILBREATH-PHASE-BOXES.md), [alternating tails](GILBREATH-ALTERNATING-TAIL.md) and [maximum cuts](GILBREATH-MAXIMUM-CUTS.md).** Suppose the first failure is a two at $n$ from a six. Use the [location conventions](GILBREATH-DODGE-LOCATIONS.md#locations-without-a-cap). Fix $17/30<\alpha<1$, $0<\lambda<21/40$ and $\epsilon>0$. For sufficiently large such $n$ at least one of the following holds on the selected three after $\lceil n^\alpha\rceil$.

1. At a state with both sides in the support of $X$, both neighbors are zero.
2. There are at least $n^{19/40-\epsilon}$ **disjoint time intervals**, each ending just before two equal moves, on each of which the then opposite neighbor is at least six and its own actual ancestry paid at least $\lfloor\lambda\log_2 n\rfloor$ times. Each payment is at least three in half-gap units.

This needs no hypothesis about attainment of the spectral edge. The rivals may have common sources. The paid cells being counted at distinct times cannot be the same.

**Proof.** Write $r=\lceil n^\alpha\rceil$. From $r$ onwards the winner is free at three until $X$, by [the entrance bound](GILBREATH-PHASE-BOXES.md#back-to-the-same-winning-three). Divide the terminal cut by three. Its maximum $M$ is at most $n^{21/40+o(1)}$ by the cited prime gap estimate. Let $e$ be the first state with a side exhausted. After that state the free steps are straight.

Assume no split after or at $r$. List all $t\ge r$ with $t+1<e$ at which steps $t+1,t+2$ agree. The last such $t$ is $n^{1-o(1)}$. Otherwise on a subsequence there is some fixed $\gamma\in(\alpha,1)$ beyond whose power cutoff the route alternates up to exhaustion and then is straight, contrary to the alternating-tail theorem. This also excludes an empty list.

Each listed state has an opposite neighbor at least two in normalized units. Otherwise one of the next two moves offers a split. Between two successive listed states $t'<t$ the steps $t'+2,\ldots,t$ alternate. For the first state use steps $r+1,\ldots,t$. By (2) at distance one these stretches have length less than $12M$. Thus the list has gaps at most $12M+1$ right up to its final element.

Set $m=\lfloor\lambda\log_2 n\rfloor$, $F=12(m+2)2^{m+1}$. For each listed $t\ge r+F+3$ the [local deadline argument](GILBREATH-DODGE-LOCATIONS.md#proof) produces a listed date $v\in[t-F,t]$ with at least $m$ actual payments on the opposite rival in $(v-F-2,v]$. Indeed an unmarked string of $F+2$ moves ending with steps $t+1,t+2$ would have to end in alternation. There is no split, and a repeated pair used by the argument lies entirely within that string. These $v$ have gaps at most $12M+1+2F$ when taken in sorted order, from within $O(M+F)$ of $r$ to within $F$ of the last listed date. Greedily keep payment intervals disjoint. We obtain
$$
              \gg \frac{n^{1-o(1)}}{M+F+1}
                       \ge n^{19/40-o(1)}
$$
of them. The timing is what prevents double counting. This last step uses genuine rival paths from the deadline argument, independently of any changes of ancestry in (2).

**OPEN.** Excluding the second alternative would force a split. At a split the two children tie with each other, so either one must go straight to survive. The marked child can still do so. Neither alternative by itself gives a loss on that child.

## Rejected ties on the selected three itself

**PROVED with the same inputs, without assuming absence of splits.** At step $j$ call the comparison on the **unchosen** side a threat if it compares three with three. Use only steps with both options inside the terminal support. For every fixed $\epsilon>0$, sufficiently late first failures at two from six must have at least
$$
                  n^{19/40-\epsilon}
$$
threats on the selected three with $w(j)\ge(\log_2 n)/32$, where $w$ counts binary runs of ones. Moreover at those high weights at least one of the following holds.

* At least $n^{19/40-\epsilon}$ threats are actual turns, meaning that steps $j$ and $j+1$ differ. They contribute to the [delayed Nim weight](GILBREATH-HOT-TURNS.md#conventions).
* At least $n^{1-\epsilon}$ threats occur at steps $j$ immediately after a split where steps $j$ and $j+1$ agree. Each of these contributes **zero** to the delayed read at $j$, despite its large date weight.

No spectral attainment assumption is needed. Without splits the first alternative is compulsory.

**Proof.** Take small $\delta>0$ with $2\delta<\epsilon$, $\delta<1/32$ and $1-\delta>\alpha$. Write $b=\lceil(21/40+\delta)\log_2 n\rceil$, $B=2^b$, $a=\lfloor(1-\delta)\log_2 n\rfloor$. All moves in $[2^{a-1},2^a)$ are interior and free on the three, since exhaustion by this time would give a forbidden straight tail. Partition into aligned blocks of $B$ steps. The high part $\lfloor j/B\rfloor$ runs through all $(a-b)$-bit words starting in one. At least half have at least $(a-b)/8$ one-runs for large $n$. Indeed their number of transitions is binomial with parameters $a-b-1,1/2$ by the bijection with successive XORs. Each one-run accounts for at most two transitions. Appending the low bits cannot decrease this count. Thus each date in the retained blocks has the claimed weight.

Within each retained block, an internal reversal gives a threat at its first step by [the rejected-side counter](GILBREATH-TIE-DODGES.md#the-counter-on-the-unchosen-side). Otherwise all $B$ moves go the same way. Starting from an integer $0\le y\le M$ in normalized units, the opposite neighbor then follows $y\mapsto |y-1|$ until it alternates between zero and one. Since $M=o(B)$ there are at least $B/3$ internal split-then-threat pairs, excluding the final step. This gives a threat in every retained block. At least half these blocks have the same type, proving the alternative since their number is $\gg n^{19/40-2\delta}$.

The count survives deleting any fixed number of time intervals of length $n^\theta$ for fixed $\theta<1$, by choosing $\delta$ also below $1-\theta$. Such deletions meet a vanishing fraction of the blocks. This is a statement about ordinary time. Residue boxes with wraparound need [the separate location argument](GILBREATH-DODGE-LOCATIONS.md).

## Reproduction

**FINITE-EXACT checks.** Run `python3 -B gilbreath_alternating_clearance.py`. The [checker](gilbreath_alternating_clearance.py) enumerates all nine-site words on $0,\ldots,3$ with a marked one at site 2, trying both four-step alternating phases. Of 1,024 free routes the local checks at distances one through four with the required nonzero parity pair give 178 paid cases and four free ones. The chosen ancestor changes in two free cases. It also checks 27,651 exterior column counts over $3P$ dates at widths one through ten, all three input phases and all starting exterior bits through distance $d-1$.
