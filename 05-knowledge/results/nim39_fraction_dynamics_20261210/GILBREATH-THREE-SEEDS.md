# Three orientation seeds independent of entrance depth

**PROVED.** For a proposed $6\to4\to3\to2$ or $6\to5\to4\to3\to2$ first failure retain the ordered prime bins of the terminal interval with repetitions. Specify the depth $k$ of arrival at 3 and the position $j$ of the incoming 4 in row $k-1$. There are at most **three** reconstructions of the entire orientation word even without the route, location of the six or direction choices. If the bins of that 4 contain no repeat, there is at most **one**. A repeat excludes the direct route.

Write $q_i=6K_i-1+2z_i$ for vertices above 3, $g_i=(q_{i+1}-q_i)/2$, $b_i=g_i\bmod2$ and $Dg_i=|g_{i+1}-g_i|$. Let $s$ be the last earlier wall one. The terminal interval consists of the final $s+2$ vertices. The core consists of $k+1$ of them, starting at relative offset $j$. It supports the 4. The [direct route decoder](../../../research/gilbreath-six-collatz.md) applies unchanged after solving the core. On *every* $k$-gap window we need
$$
                     D^{k-1}g\equiv1\pmod3.
$$
Indeed $D^kg$ consists of multiples of 3 and the preceding row contains 4 and 1. Sliding in either direction from known signs, the two candidates for the newly exposed sign produce adjacent integer apex values. Each fold $x\mapsto|x-c|$ preserves adjacency. At most one candidate survives. Reject a failed residue test or invalid ordering.

## A three-bit calculation before doing any folds

For the direct route all $k$ gaps in the core are 2 modulo 4. The same decoder determines each signed difference from $2-3(K_{i+1}-K_i)$ modulo four. The gap 2 pins a nonzero change. An equal-bin pair would have gap 1, so none is possible.

On the other route the [mod-five timing bound](../../../research/gilbreath_height_six_to_two_nested_plateau_timing_20261214.md) puts the entrance $r$ at 4 in row 2 or 3. All row-$r$ entries in the core are divisible by four. Modulo two, with $S$ the shift, this gives
$$
                 (1+S)^3b=(1+S+S^2+S^3)b=0 .
$$
There are at most eight possible words. The first three bits determine the rest by even parity of every four successive bits. Equivalently the word is cut from a four-periodic word of even weight. The pair 6 and 1 rules out both constants. Moreover a gap 1 above 3 is **exactly** a repeated bin. At *any* repeat we know $z_i=0,z_{i+1}=1$ and $b_i=1$. Starting the four-cycle there leaves exactly
$$
                         1100,\qquad 1010,\qquad 1001 .
$$
This works even for three gaps by unique periodic continuation. The middle case requires $r=2$, the others $r=3$. Indeed $r=2$ forces period two, and $r=3$ has a height-five support with two equal consecutive gaps and a change of parity. The zero sibling in forming the second 5 is a first difference zero.

For each phase recover all signs uniquely by propagating
$$
             z_{i+1}=z_i\oplus b_i\oplus((K_{i+1}-K_i)\bmod2)
$$
in both directions. Other repeats and the actual path impose further checks. For example two repeats at distance two modulo four leave just the alternating phase. This proves the bound. Summing over $j$ costs at most $3(s+2-k)$ reconstructions at fixed $k$.

In [shortcut Collatz coordinates](../../../research/gilbreath-six-collatz.md) the first $k$ sign bits of the core name one residue modulo $2^k$ per candidate. Given a parity history, increasing its input by $2^k$ increases the $k$th iterate by $3^{\#\text{odd steps}}$, an odd number. Thus the next prescribed bit selects one lift. The initial three possibilities come from gap parities. The lifts encode vertex signs. No convergence assumption enters.

## Two local restrictions on the four-payment route

**PROVED.** Suppose $r=3$ and $k\ge5$. The entire support just after extending the 4 by its first free step must be one of
$$
                (10,5,1,6,6),\quad(1,6,6,5,3),\quad(1,6,6,5,7)
$$
or a reversal. In particular the directions into rows 3 and 4 agree. Use the [two births at row three](../../../research/gilbreath_height_six_phase_births_and_modular_cluster_fence_20261214.md), $(5,1,6,6)$ and $(1,6,6,5)$ up to reflection. Extending on the side opposite the 5 would extend the three-gap 5 support at no charge, impossible by the mod-five bound. For the first birth a new left gap $e$ must satisfy $||e-5|-4|=1$, giving $2,8,10$. Both 2 and 8 next to 5 exhaust the residues modulo three. For the second birth a new right gap must satisfy $||e-5|-1|=1$, giving $3,5,7$. The adjacent pair $5,5$ is again impossible.

**PROVED.** For $r=2,3$ the congruence $y=D^{r-1}g\equiv1\bmod4$ on the core breaks at the new site on the side of entry into 3. Moreover it extends by at least $t$ sites on the other side if the next $t$ free steps all expand that way. Indeed $y$ is constant mod four inside since $D^rg$ is divisible by four, and it contains 5 and 1. For a right entry the new extreme of $y$ folds first against a 1 modulo four and then against multiples of four to produce sibling 1. Thus the new extreme is 0 or 2 modulo four. During $t$ subsequent left extensions the $t$ row-$k$ sites immediately left of the selected 3 must all vanish. The first nonzero one would propagate across the intervening zeros and become a nonzero sibling. The $t$ corresponding extra row-$(k-1)$ sites are therefore all 4. Extend $y$ one site at a time on the left. The same folding calculation to value 4 forces each added site to be 1 modulo four. Reflect for left entry.

Any four consecutive core labels, when available, distinguish the three routes. Put $f_i=(q_i-1)/2\bmod2$. In the direct case $\chi_4(q_i)=(-1)^{f_i}$ is constant. Alternating $b$ gives $f_{i+2}=1-f_i$, hence quartet sum zero. Adjacent pairs of ones in $b$ give a four-periodic $f$ with odd weight, hence quartet sum $\pm2$ of fixed sign. On prime labels bounded by $X$ the latter case forces $k\ll_\epsilon X^{\beta+\epsilon}$ from the [explicit-formula sign bound](GILBREATH-LOG-MISMATCH.md), where $\beta$ is the supremum of real parts of nontrivial zeros for $\chi_4$. The quartet calculation explains why this argument loses the alternating case.

The [stride-four theorem](GILBREATH-STRIDE-FOUR.md) gives a uniform finite margin. The decoder alone supplies no separation at arbitrarily large endpoints.
