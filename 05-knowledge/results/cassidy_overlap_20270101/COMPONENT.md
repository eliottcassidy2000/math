# Holding the pair of coordinate names fixed

**PROVED under the hypotheses and placement of [BRANCHES](BRANCHES.md), with FINITE-EXACT bounds.** Join centers that agree in any of the five outside addresses. A single pair of coordinate names works for **at least 965 fully visible alternating cycles** on a connected set of **at least 483 favorable centers**, using at least **16 of the 53 retained branches and 16 labels in each erased coordinate**. Every center contributes at least one of the cycles for this pair. More generally the following guarantees hold separately.

| Allowed pair | Required centers | Centers in one component | Cycles there | Classes in each projection |
|---|---|---:|---:|---:|
| Any of the ten | Favorable | 483 | 965 | 16 |
| Within any prescribed three coordinates | Favorable | 375 | 749 | 13 |
| Any of the ten | All twelve changed contacts visible, center visible | 400 | 800 | 13 |
| Within any prescribed three coordinates | All twelve changed contacts visible, center visible | 174 | 348 | 11 |

In particular one can insist that both names come from erased coordinates, even after excluding any one of the four. The pair and component can depend on the comparison and row of this table. The connectedness is by shared addresses, including addresses outside the pair. The [joint witnesses along changed edges](SHARED.md) concern a different relation.

## Averaging the weights

At a favorable center of six losses put $w=2-r_v\in\{1,2\}$ for the guaranteed number of surviving cycles per pair of equal signs. The [incidence estimate](BRANCHES.md#why-count-the-same-hidden-site-twice) gives $\sum w\ge4844$. There are at least four equal-sign pairs out of ten, and at least one in every prescribed triple of coordinates. Hence some fixed pair gets total weight at least $\lceil 4\cdot4844/10\rceil=1938$, or $\lceil4844/3\rceil=1615$ in the triple version. Restricting to the [2,086 or more completely visible centers](SHARED.md#counting-centers-with-all-contacts-visible) yields at least 835 or 696 centers for some pair, now with weight two each.

For the pair chosen take all qualifying centers with the indicated sign equality and form their components. Distinct components use disjoint classes in every coordinate. Their total class budget, counting coordinate names separately, is at most $53+4\cdot56=277$.

## Integer incidences outside one component

Let a component use $r_i$ classes in coordinate $i$, with $r_0=b$ for the branch coordinate. Let $r=\sum r_i$, $s$ be its size, and for each of the 2,968 sites let $j$ count its memberships in the selected classes. Then
$$
     \sum j=53r+3b,\qquad
     \sum\binom j2\le\sum_{i<l} r_i r_l=:P.
$$
These follow from the class sizes and injectivity in each pair of coordinates. Every component member has $j=5$. Since $(j-k)(j-k-1)\ge0$ on integers, for each $k=0,1,2,3$ we have
$$
         \binom{5-k}{2}s\le
            P-k(53r+3b)+\binom{k+1}{2}2968.                      \tag{1}
$$
The other sites are essential here. Applying only the $k=0$ bound discards the cost of their forced memberships.

Let $a$ be the smallest erased projection size and $h$ the sum of the other three. At fixed $a,b,h$ the most generous bounds use the other three sizes as equal as possible, since this maximizes $P$ and the smallest of the three. The product bound on $s$ from the two smallest projections is then $a\min(b,\lfloor h/3\rfloor)$. The [checker](componentcheck.py) takes the minimum with (1) and maximizes over these triples at fixed $r$ and minimum projection $x=\min(a,b)$, giving $C(r,x)$. Infeasible negative bounds may be replaced by zero.

For a required minimum projection $v$, suppose no component with $x\ge v$ carries more than $2L$ weight. At fixed class budget $r$ an upper bound for half the weight is
$$
        D(r)=\max\left\{\max_{x<v} C(r,x),\
                               \min(L,\max_x C(r,x))\right\}.
$$
This is an integer upper bound even when half the weight is not integral. With $F(0)=\cdots=F(4)=0$, the recurrence
$$
          F(r)=\max\{F(r-1),\max_{5\le j\le r}(D(j)+F(r-j))\}
$$
therefore bounds half the total weight from above. For $(L,v)=(482,16),(374,13),(399,13),(173,11)$ it gives $F(277)=968,807,834,692$, respectively. Doubling contradicts each corresponding weight lower bound. Thus some qualifying component has weight at least $2L+1$, or at least $2L+2$ when all its weights are two. Each center contributes at most two to this accounting. This proves the table.

**Reproduction.** Run `python3 -B componentcheck.py | diff -u componentcheck.out -` here. The [output](componentcheck.out) covers 247,828 class triples. Raising either component threshold by one separately defeats these particular relaxed budgets. This does not establish attainability by an actual completion.
