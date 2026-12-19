# The integer price of repeatedly dodging a tie

**PROVED on arbitrary nonnegative integer difference triangles.** Stay at a fixed positive height $h$ on the same larger-parent route. An R extension retains its column and an L extension moves it left by one. Each free step compares $h$ to zero. A *choice* means that both adjacent entries on the current row are zero, so both directions would be free locally. This does not guarantee that either alternative reaches a specified target. At a *tie dodge*, one neighbor is zero and the other is $h$. At a *block by a larger entry*, the opposite neighbor exceeds $h$.

* **Every change of direction between two free steps dodges a genuine tie on the first step.** No cap is needed, even on the opposite neighbor.
* Among repeated blocks $L^{q_1}R\cdots L^{q_m}R$ with $q_i\ge2$, avoiding every choice during the L steps uniquely forces the $m$ original right-hand integer entries. The least possible greatest height among those entries is $h$ times
$$
               2,5,15,47,148,466,1467,4618,\ldots
$$
at $m=1,2,\ldots$. Every bound is attained. At the end the growth ratio tends to $3.147899\ldots$.
* On a general free route, every **bounded** starting cut eventually forces a choice or alternation, by [the imbalance bound](GILBREATH-IMBALANCE-RECORDS.md), up to the final one-sided tail. Large entries can postpone this transition.

The [straight-run test](GILBREATH-STRAIGHT-WING.md) diagnoses a proposed continuation after a long run. Here we observe the direction actually taken. The [alternating-turn result](GILBREATH-HOT-TURNS.md) gives a period-three parity pattern, while the cost below also detects integers invisible to parity.

## The counter on the unchosen side

Suppose $q\ge1$ free L steps are followed by a free R. Let $v$ be the right neighbor at the start. Each L step changes that neighbor by the fold $v\mapsto|v-h|$. Before R it must be zero. Thus
$$
                   v=ah,\qquad 0\le a\le q,\qquad a\equiv q\pmod 2 .
$$
At offset $j=0,\ldots,q-1$ in the L run its height in units of $h$ is $a-j$ for $j\le a$ and $(j-a)\bmod2$ thereafter. In particular the last L evades an actual tie. There are **exactly $(q-a)/2$ choices** during the L steps. Reflect for R. A maximal sequence of forced tie dodges alternates, since avoiding a tie changes the neighbor to zero on the next row. On a binary cut in $\{0,h\}$ the count is $\lfloor q/2\rfloor$. At $q=2$, the two initial triples $(0,h,0)$ and $(0,h,2h)$ show why parity alone cannot count genuine choices. Add a further zero to the left to test LLR in both examples.

## A forced integer lift on one side

Normalize by $h$. Write the first $m$ right-hand entries at the start in order of increasing distance, as coefficients of $F(z)$ starting at degree **zero**. Take a route $L^{q_1}R\cdots L^{q_m}R$, $q_i\ge2$, free throughout with no choices during its L steps. No restriction is placed on the hypothetical other direction at R steps. Use the same notation $F_{\rm tail}$ for the $m-1$ sites just after $L^{q_1}R$. The exact inverse is
$$
 F(z)=\sum_{a=1}^{q_1}(1-z)^{-a}
        +\frac{z}{(1-z)^{q_1+1}} F_{\rm tail}(z)\pmod {z^m},       \tag{1}
$$
with ordinary integer coefficients. For an empty word take zero. This is a reversible construction for this wing. Feasibility on the left is independent, since on that side the known marked height supplies the boundary.

To see uniqueness, the reverse of R prepends zero and reconstructs outward by cumulative sums or differences. If the later vector $v$ has $v_0\ge2$, $v_{i+1}\ge 2v_i+1$, the only nonnegative option is addition. Indeed $v_i>\sum_{j<i} v_j$. This produces $y_0=0$, $y_i=\sum_{j<i}v_j$ for $i\ge1$, so $y_1\ge2$ and $y_{i+1}\ge2y_i+2$ for $i\ge1$.

At the reverse of an L the new first entry has to be $w_0=y_0+1$ by the no-choice counter. Each later entry is $w_{i-1}\pm y_i$. Put $\delta_i=y_i-w_{i-1}$. We have $\delta_1\ge1$ on the first reversal. When positive it forces addition, then
$$
              \delta_{i+1}=\delta_i+y_{i+1}-2y_i\ge\delta_i.
$$
Hence $w_i\ge 2w_{i-1}+1$. On each further reversal $w_0\ge1$ guarantees the new initial strict inequality $w_1>w_0+1$. After all $q_1$ reversals the nearest entry is $q_1\ge2$, ready for the next block. For a one-site vector only the counter is used. These two operations are $F\mapsto zF/(1-z)$ at R and $F\mapsto(1+F)/(1-z)$ at L, proving (1).

Conversely reverse the given word on both wings, always using the positive choices, starting with no further sites at the end. On reversing an extension into a wing prepend zero and take cumulative sums there. On the other wing increment the nearest entry and extend by positive cumulative sums, ignoring an empty wing. This realizes the prescribed route at height one with no choices whenever both directions will still be used. For the last one-sided tail, unused exterior cells can be supplied independently if desired. Scaling restores $h$. Thus the displayed right-hand lower bound is sharp for that side.

## The minimum and the prime consequence

Formula (1) is coefficientwise nondecreasing in each $q_i$. Taking every $q_i=2$ and extending indefinitely gives
$$
             F_{\min}(z)=\frac{(1-z)(2-z)}{(1-z)^3-z}.
$$
The denominator has a unique root $r$ of least modulus, positive with $(1-r)^3=r$. Indeed $|1-z|\ge1-|z|$, strict off the positive ray for $|z|<1$. The pole is simple and its numerator nonzero, so the last required coordinate is $\asymp r^{-m}$. At normalized maximum $M$ a train with no L choices therefore has at most $\log M/\log(1/r)+O(1)$ blocks. Even allowing choices, every consecutive stretch of blocks free of L choices obeys the same bound and the exact coefficient threshold. If $H$ is the number of displayed coefficients (continued by this recurrence) at most $M$, the number of blocks with an L choice is at least $\lfloor m/(H+1)\rfloor$.

For the first $N$ prime half-gaps the [maximum estimate](GILBREATH-MAXIMUM-CUTS.md) bounds each cut by $N^{21/40+o(1)}$. Thus already $((21/40)/\log(1/r)+\epsilon)\log N$ such consecutive blocks on an unbroken three force a genuine choice somewhere on their L steps, for every fixed $\epsilon>0$ and sufficiently large $N$. The $q_i$ may vary arbitrarily. This does not prove a paid comparison. The binary realization of any finite direction word, by prescribing each new endpoint to make the skipped sibling zero, has all these options and can still follow the whole word.

The restriction $q_i\ge2$ matters. For $LRLR$ both $(1,0)$ and $(1,2)$ on the right are feasible in units of $h$. Reversing the second L in chronological order gives the same nearest value one, and at the earlier L the inverse comparison can use either sign. The literal alternating binary example permits arbitrary length with no choice.


**FINITE-EXACT illustrations.** Run `python3 -B gilbreath_tie_dodges.py` here. The [checker](gilbreath_tie_dodges.py) builds both wings and follows the actual comparisons on the 1,364 words with $1\le m\le5$ and $2\le q_i\le5$. Separately, for $m\le3$ it tests every possible initial normalized right vector on $0,\ldots,16$ against each such word directly. Of 319,124 trials exactly 18 pass, all given by (1).
