# A maximal parity minority from one spike at a first wall failure

**PROVED for positive integer tapes.** For every power of two $Q\ge1$ there is a tape beginning with 1, with one 5 and all other entries at most 2, on which the wall is binary up to its last cell and that cell is 2. Every [positive chain](GILBREATH-CHAINS.md) of that first failure has exactly the heights
$$
 5\longrightarrow4\longrightarrow3\longrightarrow2.
$$
The [parity minority counts](GILBREATH-CHAIN-RANK.md) are $(0,Q,0)$, yet the entire chain has **one parity switch**. Two constructions distinguish which value is in the minority. In the second construction $Q$ is the largest minority possible at its stage width $2Q+1$, and all $Q$ minority fours share a single top ancestor.

The examples separate three questions. Which fours are available as pivots? Which contribute in the Pascal parity formula? Which is the actual larger-parent winner? The answers can differ even on a first failure. The long constant stretches in these tapes violate the prime wheel at 3.

## Two short words and their dyadic expansions

Use $Dv_i=|v_{i+1}-v_i|$ and $A(t,x)=(D^tg)_x$ on $g_0,\ldots,g_n$. Write $a^l$ inside a word for $l$ repetitions of $a$. The positions below are zero-based. In each family set $g_{6Q}=5$, put a 2 at the specified positions, and fill every other site with 1.

| Family | Last depth $n$ | Positions of the twos | Middle positive word | Minority |
|---|---:|---|---|---|
| A | $8Q$ | $Q,2Q$ | $(1^Q,4^{2Q+1})$ | $Q$ ones |
| B | $10Q$ | $Q,2Q,3Q,4Q,9Q,10Q$ | $(4^Q,1^{Q+1})$ | $Q$ fours |

Subtract the constant 1 from the top. This preserves all positive-depth rows. The remaining entries are supported on the $Q$-lattice, with compressed words
$$
 b_A=(0,1,1,0,0,0,4,0,0),\qquad
 b_B=(0,1,1,1,1,0,4,0,0,1,1).
$$

**Dyadic rule.** On a tape supported on the $Q$-lattice, $D^Q$ takes one ordinary absolute difference of the compressed word and leaves the output supported on that lattice. Indeed a width-$(Q+1)$ window starting at a multiple of $Q$ has only its two endpoints available. Until the final comparison they travel inward separately through zeros. Any other window has at most one interior mark. A single mark of any height propagates by binary Pascal times that height. At depth $Q$ the only odd binomial coefficients are at the two ends, so this interior mark vanishes.

It follows that at time $jQ$ the compressed entries are $D^jb$. For $0\le l<Q$ the value at column zero at time $jQ+l$ is still the first compressed entry since its window sees only the left endpoint. At time $jQ+Q-1$ each compressed entry at $iQ$ occupies the entire interval $[(i-1)Q+1,iQ]$ clipped to the row, since all binomial coefficients at depth $Q-1$ are odd. This expands each entry except the first to $Q$ copies. These statements concern the translated tape at time zero.

The compressed wall values starting at time zero are
$$
 (0,1,1,0,0,1,1,0,2)\quad\text{and}\quad
 (0,1,1,1,1,0,0,0,0,0,2).
$$
Restoring $g_0=1$ gives $A(t,0)\le1$ for all $t<n$, with $A(n,0)=2$. No assertion about first failure requires a search beyond the two compressed words.

## Every chain and every pivot

Put $p$ for the row of the middle positive interval, $r$ for the row of the last positive interval and $x=n-r$ for the column of its unique 3.

| Family | $p$ | $r$ | $x$ | Compressed row for $p$ | Compressed row for $r$ |
|---|---:|---:|---:|---|---|
| A | $4Q-1$ | $7Q-1$ | $Q+1$ | $D^3b_A=(0,0,1,4,4,4)$ | $D^6b_A=(1,1,3)$ |
| B | $3Q-1$ | $5Q-1$ | $5Q+1$ | $D^2b_B=(1,0,0,1,3,0,4,1,1)$ | $D^4b_B=(1,1,1,1,1,1,3)$ |

The expansion rule makes row $r$ exactly $(1^x,3)$. This is the last positive supporting word before the final 2. Its subsequent rows contain only 0 and 2 and a strictly positive one before the apex would be constant, killing the apex. The unique choice of pivot is the 3 at $x$.

The part of row $p$ supporting this 3 starts at $x$ and ends at $n-p$. The same expansion gives precisely the middle words in the first table. Their subsequent rows have alphabet $\{0,3\}$, so the same reasoning proves last positivity. In particular the minority in family A consists of **ones**. It is the larger set of $2Q+1$ fours that supplies the pivot choices there. Family B has $Q$ choices and these are the minority sites themselves.

For every one of those fours at column $y$, the width-$(p+1)$ top interval $[y,y+p]$ contains the 5 at $6Q$ and only ones otherwise. Indeed $2Q+1\le y\le4Q+1$ in A and $5Q+1\le y\le6Q$ in B. Its first differences are 0 or 4, so the top is the last positive word before this four. Its unique maximum is the same 5 for every choice. Both outer stages have constant parity, even though their heights vary. This proves the chain assertion and the switch count for every pivot choice.

### Which fours feed the three?

Use indices **relative to the middle word**. The Lucas column lists the high sites whose normalized bits enter the odd apex sum. The winner column follows the strictly larger parent, starting at the 3.

| Family | All four sites | Lucas four sites | Winning four |
|---|---|---|---:|
| A | $Q,\ldots,3Q$ | $Q,2Q,3Q$ | $Q$ |
| B | $0,\ldots,Q-1$ | $0$ | $Q-1$ |

For the Lucas test subtract the smaller value and divide by 3. The submasks of the depth $3Q$ are $0,Q,2Q,3Q$, and those of $2Q$ are $0,2Q$. For the actual comparison take **one** difference. In both families the only positive result is the 3 at $Q-1$. Hence any positive descendant traces to this unique comparison, whose larger parent is on the right in A and on the left in B. In family B when $Q>1$ the only Lucas four and the actual winner are different.

More explicitly, write R for choosing the right parent and L for choosing the left one, going backward from the final 2 to the top. The complete paths are
$$
 \text{A}\quad \mathrm R^{2Q}\mathrm L^{2Q}\mathrm R^{4Q},
 \qquad
 \text{B}\quad \mathrm R^{6Q}\mathrm L^{4Q}.
$$
The final positive interval contributes $\mathrm R^x$. Backtracking the single remaining 3 in the middle stage takes $Q-1$ right steps then $r-p-Q$ left steps. This follows from the [single-mark direction rule](GILBREATH-DYNAMIC-BREAKS.md#directions-from-two-marks), since the lowest set bits of $r-p-1$ sum to $Q-1$ before its one remaining high bit. The comparison making that 3 then selects the indicated four. In A its top 5 is at the right endpoint of the supporting word and in B at the left. Thus an unbounded minority also coexists with at most two turns and just three units of total loss.

## A general distinction between sites and runs

**PROVED.** In a positive word of maximum at most 5, take any strictly positive interval in $\{1,4\}$ at row $r\ge1$. The sets of top winners of distinct four-runs on that interval are disjoint. Thus if $S$ is the number of switches there, at least $\lceil S/2\rceil$ different top fives are needed. The same assertion applies locally if the entire top support of the interval has cap five.

The first row has cap four, so a four at row $r$ has a width-$r$ first-row cut in $\{0,4\}$ by [maximum survival](GILBREATH-MAXIMUM-CUTS.md#one-cut-per-attained-height). The top winner must be a 5, since the first positive comparison pays at least one. Two fours from the same 5 have distance at most $r$, as both top supports must contain it. Their first-row cuts therefore touch or overlap. Every intervening row-$r$ cell has a first-row cut inside the union, hence is 0 or 4. Positivity forces all of them to be fours, proving the assertion. More generally with cap $h+1$ the same reasoning separates distinct $h$-runs inside any positive row interval, for $h\ge2$.

**Boundary on primes.** For prime half-gaps above the prime 3 with cap five, the [mod-three drop at depth two](../../../research/gilbreath-cap-ten-prime-wheel-210-2310-sharp-second-drop.md) already forbids fours at $r\ge2$. The gap labels 1 and 5 must alternate on a pure extremal block, annihilating the second difference. Thus the construction refutes an ancestry inference based just on counting minority sites. Extending a switch-to-ancestor bound beyond local cap five is a separate question.

## Checks

**FINITE-EXACT.** Run `python3 -B gilbreath_merged_spike.py` in this directory, standard library only. The [checker](gilbreath_merged_spike.py) constructs both full triangles for $Q=1,2,\ldots,256$ through powers of two. It checks the first failure, the last positive rows, all pivot cones, the Lucas sites and the winning paths. At $Q=256$ the respective pivot counts are 513 and 256. It also checks the distinct-run statement on all 97,650 positive tapes of lengths 2 through 7 over $1,\ldots,5$, with 55,584 four-runs across their positive-depth rows.
