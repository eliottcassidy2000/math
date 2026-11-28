# Even six-sheet Neményi repairs: the exact price of moving the apex

2026-11-28. This sharpens the [common arc-repair theorem](../nemenyi_common_arc_repairs_20261128/) for the strong marked literal +2 family with core reversal masks 70818 and 332962 and addresses $(2^a-1,2^a)$, $a\ge1$. These tournaments have order $8+2a$. Throughout, the distinguishing arc is kept unchanged in both hosts. A **shared** repair may abandon the rest of the marking; a **full-mark** repair must retain the three-pair sheet involution on off-axis comparisons. “Stress” again means the local plane determinant model of the earlier note, not arbitrary elasticity.

| Repair rule | Shared distance | Full-mark distance |
| --- | ---: | ---: |
| Apex incidence fixed | $4a+4$ | $4a+4$ |
| Apex incidence editable | $\min(a+4,7)$ | $\min(a+4,8)$ |

There is an exact interpolation. Give an edited apex arc price $\lambda\ge0$ and any other edited arc price 1. For **every $a\ge5$**, the minimum weighted costs are
$$
 D_{\rm shared}(\lambda)=\min(4a+4,\;2a+3+2\lambda,\;3+4\lambda),\qquad
 D_{\rm mark}(\lambda)=\min(4a+4,\;4+4\lambda).
$$
So the shared relaxation has a genuine intermediate phase: an optimum with exactly two apex flips beats both the fixed-apex and four-flip plans for $a<\lambda<a+1/2$. With the full mark, there is no strictly intermediate phase. These are weighted statements, not a claim that an arbitrary hard apex-edit budget can be solved by the same compression.

## 1. Exact clone compression

The ordinary flanks consist of a transitive left group $L$ of $a$ tag-one sites and a transitive right group $R$ of $a$ tag-one sites followed by one tag-zero site $W$. A tag-one site is beaten by the apex. All sites within $L$ have identical comparisons to sites outside $L$, and likewise for $R$. The packet has original apex tags $(1,1,0,0,0,0)$.

Given any common repair, take the order obtained by switching the repaired apex to a source, with the active axis $(4,5)$ consecutive. For the full mark take all three sheet pairs consecutive and keep their repaired apex tags equal in each pair, as in the previous theorem. Choose a uniform representative from each of $L,R$, independently. Keep its repaired apex tag and its relative position in the block order. Expand each representative to its entire transitive group, with the same repaired tag and no internal edits. The expected cost on every cross-group set of arcs, and on the apex arcs to each group, equals its original cost. Internal group cost drops to zero. Core costs are unchanged. Thus there is an optimum using both groups as blocks even when apex changes are allowed and penalized. Fixing the apex also commutes with this argument.

The nine effective non-apex labels are the six packet sites and $L,R,W$ of weights $a,a,1$. For each repaired apex sign assignment (512 choices before marking constraints), gauge it to a source. The backward-arc cost between blocks is the sum of the products of the corresponding vertex weights. This is the exact block ordering problem, not a relaxation. Equality of tags is enforced on the three pairs in the full-mark mode, but not on $(4,5)$ in the shared mode.

## 2. Why fixed incidence forces linear cost

In the original apex gauge the four tag-zero sites $i$ have directed triangles $L\to R\to i\to L$. The two tag-one sites have $L\to i\to R$. Every order has cost $Aa^2+Ba+C$ with $A=0$ if $L$ precedes $R$, otherwise $A=1$. In the former case $B\ge4$ and in the latter $B\ge2$. Hence the cost at $a$ is at least the cost at 1 plus $4(a-1)$: for $A=1$ the difference is at least $(a^2-1)+2(a-1)=4(a-1)+(a-1)^2$. The exact cost at 1 is eight in both modes.

The gauge order $[4,5],[2,3],W,L,[0,1],R$ attains the lower bound. It edits the four ordinary core arcs on pairs $43,52,20,31$ and the $4a$ comparisons from $R$ to the four tag-zero core sites. The original direction on each marked axis sets the internal order of its block.

## 3. Finite certificates and the price phase diagram

When incidence is editable, setting the four tag-zero core sites to tag one makes the long flanks compatible with the order $W,L,\mathrm{core},R$. Only the core requires further repairs. In shared mode use core order $[2],[0],[3],[1],[4,5]$, editing core pairs $21,24,35$; in full-mark mode use $[0,1],[4,5],[2,3]$, editing $02,13,43,52$. The respective totals are seven and eight. Alternatively, retag only the $a$ sites of $R$ and take order $[4,5],[2,3],R,W,L,[0,1]$; this edits the same four core pairs as in the anchored plan, for a total of $a+4$. The distance is nondecreasing with $a$ by induced restriction to fewer clones. Exact finite minima at $a=1,2,3$ are $5,6,7$ in shared mode; at $a=1,2,3,4$ they are $5,6,7,8$ in full-mark mode. These finite checkpoints, the explicit constructions and monotonicity prove both formulas at unit price.

For the price diagram, write the cost of a candidate as
$$
 Aa^2+Ba+C+\lambda(da+e),
$$
where $d$ counts flipped tags of long groups, and $e$ the other flipped tags. Enumerate apex signs and run the subset-order recurrence, keeping the least constant $C$ for each pair $(A,B)$ on each subset; at the final subset one can aggregate by $(A,B,d,e)$. The coefficient ranges $A\le1$ and $B\le14$ follow because there is just one long-group pair and $2\cdot7$ long-group to singleton incidences before any sheet contraction. The replay obtains 616 shared and 592 marked entries. The three predicted shared expressions and the two marked expressions occur in these lists.

To certify the lower envelope for all $a\ge5$, it suffices to check $\lambda=0,a,a+1/2$ in shared mode and $\lambda=0,a$ in full-mark mode. Between these prices each candidate is affine; above the final price each is nondecreasing and the proposed bound is constant. At each test price the difference is a polynomial $qa^2+ba+c$. The replay certifies $q\ge0$, $25q+5b+c\ge0$, and $10q+b\ge0$ for every coefficient entry and test price. These are finite integer comparisons after multiplying half-price inequalities by two, and prove nonnegativity on the full range $a\ge5$. The same replay checks the exact small-order minima and the unit-price formulas through $a=14$.

Run **node replay.js**. The linear growth at fixed apex comes from conflicting comparisons with many separate flank sites. Freeing the apex can exchange those many comparisons for edits in a fixed six-site packet.
