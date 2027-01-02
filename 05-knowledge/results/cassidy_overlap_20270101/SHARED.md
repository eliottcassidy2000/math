# The same changed contact witnessed at both ends

**PROVED with the hypotheses and placement of [BRANCHES](BRANCHES.md).** Among the 53 retained branches at least **3,717 removed edges and 3,717 added edges** admit the following joint witness. At both ends there is a fully visible alternating cycle of length 4, 6 or 8 using the **same two coordinate names** and containing the other end in the local comparison. Both centers themselves change readings. The pair of coordinate names may vary from one edge to the next.

There are at least 67 unordered branch pairs supporting such witnesses in each direction. Also the graph of doubly witnessed changes has a nonempty subgraph of minimum degree four, even if any two branches are omitted first. For up to five omitted branches it still has a nonempty subgraph of minimum degree three. The deletion here restricts the graph of centers and their edges. The witnessing cycles are evaluated on the full template.

## Counting centers with all contacts visible

Use $n=2968$, $x,u$ for the five-loss and untouched counts, and $r_v$ for the number of hidden contacts among the twelve changed neighbors of a six-loss site. Let $P$ consist of visible six-loss centers with $r_v=0$. The sum of $(2-r_v)_+$ over visible six-loss centers is at least $2(n-x-u)-672$ by [the repeated-contact bound](BRANCHES.md#why-count-the-same-hidden-site-twice). The summand is at most one plus the indicator of $P$, so
$$
             |P|\ge n-x-u-672\ge2086.
$$
This also gives at least 38 branches with such centers.

At a site of $P$, number the removed and added neighbors independently. Each of the five bijections from the removed set to the added set has a permutation sign. For two sites $v,w$ of $P$ attach to each of the five coordinates the pair of its signs at $v$ and $w$. Two of the five have the same sign pair, since only four pairs of signs exist. Renumbering the six-sets does not change this equality. For these two coordinates the [parity argument](../cassidy_bias_20261231/LOOPS.md#the-parity-comparison) at either end gives two alternating cycles covering all twelve neighbors. Every vertex of both cycles is visible. Thus if $vw$ is a changed edge the cycle containing the slot of $w$ at $v$, and the cycle containing the slot of $v$ at $w$, give the claimed joint witness.

## The remaining graph after omissions

Let $s$ count centers of $P$ left after omitting $b\le5$ branches. Then $s\ge n-x-u-672-56b$. In either direction the $s$ centers have $6s$ changed incidences, while all other sites together have at most $6(n-s)-x-6u$. Consequently the number of changed edges in that direction with both endpoints in the remaining set is at least
$$
     6s-3n+x/2+3u
      \ \ge\ 3n-4032-336b-11x/2-3u
      \ \ge\ 3717-336b
$$
by $x+6u\le210$. For $b=0$ each branch pair carries at most 56 of these edges per direction by the matching property, and $66\cdot56<3717$.

The two edge sets are disjoint. Their union on the surviving centers has at least $12s-6n+x+6u$ edges. Subtracting $3s$ gives at least $1176-504b$ by the same substitution. Subtracting $2s$ instead gives at least $3262-560b$. Successively discarding vertices of degree at most three in the first case, or at most two in the second, cannot remove the whole graph when the corresponding margin is positive. This proves the degree claims.

For every two favorable centers in the broader sense of BRANCHES the same sign-pair pigeonhole argument gives a common coordinate pair with at least one surviving cycle at each end. Thus the large component after five branch omissions also admits this common choice along each of its links. Here the centers share an outside address and the other endpoint need not occur on the surviving cycle. A single choice working throughout a whole component has not been proved. These incidence conclusions do not imply a second completion or contradict girth in a Moore graph.
