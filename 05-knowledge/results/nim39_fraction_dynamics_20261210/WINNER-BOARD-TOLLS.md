# Every prime parity board can coexist with a two-payment winner

**PROVED for an integer surrogate. OPEN for actual primes.** The 39 line tests, the entire knight tour and even the complete binary Gilbreath array together do not force a winner path to pay a logarithmic bill. This remains true with the **actual prime sign at every rank**, an arbitrarily long genuine prime prefix, prime-counting asymptotics, a logarithmic gap cap, growing wheel avoidance and coprimality on the first two rows of the marked cones.

Here is the small example before the general theorem. Let $p_0=3$ and $g_i=(p_{i+1}-p_i)/2$. Start at rank $x=1200$ and take $402$ consecutive half-gaps, from prime $9743$ through $13553$. The apex depth is $t=401$, so $x<3t$. Compare three other positive integer tapes constructed below. **Every** parity cell agrees, hence every sampled $8\times8$ parity board is identical across the four instances, with full affine dimension 64 and ordinary line rank 39.

| Input | Relative source | Source height | Nonzero payments in time order | Apex |
|---|---:|---:|---|---:|
| Actual consecutive primes | 179 | 10 | 2, 1, 4, 1, 1 | 1 |
| Wheel 3 | 178 | 24 | 17, 4 | 3 |
| Wheel 15 | 178 | 114 | 83, 16 | 15 |
| Wheel 105 | 178 | 894 | 683, 106 | 105 |

The real path pays at steps 1, 2, 4, 5 and 9. The constructed paths pay at 1 and 2. The exact [prime-board ranks](PRIME-BOARD-SPAN.md) control what linear observations can recover, while the [parity route](../../../research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md) can select a different source from the integer tournament. The integer **row-two gcd** on this packet distinguishes all four examples.

## The infinite statement

Write $D$ for the adjacent absolute difference, and let $b_i=g_i\bmod2$. The winner of a positive child is its strictly larger parent. Its payment is the smaller parent, so the total from a source to the apex is the source height minus the apex.

Fix $0<c<c_0<1/2$. There exists an increasing sequence of odd integers $q_i$, starting with any prescribed finite initial segment of the odd primes, such that

1. $q_i\equiv p_i\bmod4$ for **all** $i$. Thus $u_i=(q_{i+1}-q_i)/2$ has precisely the true half-gap bits, including every [logarithmic shift-mismatch count](GILBREATH-LOG-MISMATCH.md), with all the same locations. The parity arrays coincide at every depth.
2. $q_i\sim i\log i$, the gaps are $O(\log q_i)$, and eventually $q_i$ avoids all prime divisors at most $c\log\log q_i$.
3. There are arbitrarily large $x$ with a marked apex at $t=\lfloor x/3\rfloor+1$ or $\lfloor x/3\rfloor+2$, and also arbitrarily large $x$ at $t\sim x\log x$. At these apices
$$
 (D^tu)_x=W,\qquad W=\prod_{3\le p\le c_0\log\log x,\ p\text{ prime}}p
   =(\log x)^{c_0+o(1)}.
$$
The actual integer winner in this tape pays **exactly twice**, both in the first two steps, for total cost at most $13W=o(\log t)$. On its cone the gcds of rows zero, one and two are respectively $1,1,W$.

This combines the [growing-wheel density construction](../../../research/weil_gilbreath_growing_wheel_cramer_gap_countermodel_20261214.md), the [quadratic residue screen](../../../research/hardy_gilbreath_depth_two_quadratic_wheel_20261214.md) and the [warm-up of a periodic carrier](../../../research/gilbreath_synthetic_no_binary_wall_with_joint_residue_statistics_20261213.md). The extra problem is to keep the entire given nonperiodic binary tape while making the skipped **integer** siblings small at the exact ancestor selected by that tape.

## 1. Selecting cones from actual prime parity

For either increasing non-strict integer function
$$
 f(x)=\lfloor x/3\rfloor+1,\qquad f(x)=\lceil x\log x\rceil
$$
there are arbitrarily large $x$ with $(D^t b)_x=1$ at some $f(x)\le t\le f(x+1)$. Otherwise the region $i\ge X$, $s\ge f(i)$ is all zero: for $s>f(i+1)$ use the two parents and induct on $s$. Hence the entire column at $X$ vanishes from depth $f(X)$ onward. The row at $f(X)$ vanishes from $X$ onward too, since its first one would propagate to that column. Passing to a dyadic depth $P\ge f(X)$ forces $b_i=b_{i+P}$ on a tail by $(1+S)^P=1+S^P$ over $\mathbb F_2$. This contradicts the [actual shift theorem](GILBREATH-LOG-MISMATCH.md).

Choose such cones successively, alternating the two choices of $f$, with the next $x$ more than four times the previous right endpoint. Within one cone reindex $b_x,\ldots,b_{x+t}$ locally as $b_0,\ldots,b_t$. The odd apex has a unique backward path of ones in the XOR triangle. Each pair above a one consists of one zero and one one. Let $j$ be the starting column of the visited row-two cell, so $b_j\ne b_{j+2}$.

We use a second property of these real bits. Every consecutive interval of $\lfloor x^{3/4}\rfloor$ available columns in this cone contains $\gg x^{1/12}$ positions with $b_i\ne b_{i+2}$ for large $x$. Indeed these are odd row-two cells. The [fixed-depth short-interval theorem](../../../research/fermat_gilbreath_short_interval_odd_cells_and_filter_rank_20261214.md), from [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3), supplies one inside every sufficiently late prime-value interval $[Y,Y+Y^{5/8}]$ with the whole cone there. Here the primes are at most $O(x\log^2x)$ by prime counting. A rank interval of the stated length has value span at least its length and fits $\gg x^{1/12}$ disjoint such intervals, since $3/4-5/8>1/12$.

## 2. Preserving the whole binary tape while amplifying row two

Put $H=\lfloor\log x\rfloor$ and $L=\lfloor x^{3/4}\rfloor$. By the prime number theorem for the primorial, $W^2=o(H)$. Work at large enough $x$ that $H\ge16W^2$. We construct half-gaps $u_i$ on the cone. We want
$$
 u_i\bmod2=b_i,\qquad d_i=|u_{i+1}-u_i|\equiv1\bmod W,
 \qquad |d_{i+1}-d_i|=W|b_i-b_{i+2}|.
 \tag{1}
$$
The last equality is $D^2u=W D^2b$ on the whole cone. Hence every later row is the binary row times $W$, so the selected apex is $W$. The same backward path of ones wins to row two, paying zero on the way. Only $u_j,u_{j+1},u_{j+2}$ can affect its last two backward steps.

On each flank use alternating high and low slots. Far from $j$ we want highs $H+O(W)$, lows $O(W^2)$. Both slot types are small close to $j$. In each flank of length at least $3L$ choose as high parity the parity of indices containing more changes $b_i\ne b_{i+2}$, breaking ties freely, measured over $L$ successive positions at distance between $L$ and $2L$ from $j$. This supplies more than $H$ changes by §1. On a shorter flank take the same parity as the other flank, or either parity if both are short.

For odd squarefree $W$ choose a residue $s$ such that $1-s$ is a nonzero nonsquare at each prime dividing $W$, by CRT. In a pure alternating region the low and high half-gaps will be respectively $-1/2$ and $1/2$ modulo $W$. The corresponding odd labels just before them have residues $s$ and $s-1$, both units. Each gap advances a label by $2u_i$.

### Same high parity

On the central three slots $j,j+1,j+2$ set
$$
 u_i=B+(W+1){\bf1}_{i\text{ high}}+W b_i
$$
with $B$ even, $2W\le B<4W$, $B\equiv-1/2\bmod W$. High slots strictly exceed low slots. The two absolute differences have difference in absolute value $|u_j-u_{j+2}|=W$, as wanted. Extend the flanks as described below.

### Opposite high parities

Now both flanks are long. Take $m=j$ or $j-1$ so $m$ is low on the left and put $h=m+W+1$. Thus $h$ is high on the right. Choose $4W\le u_m<6W$ in the requested parity and with $u_m\equiv-1/2\bmod W$. Set
$$
 d_i=W+1+W(b_i\oplus b_{i+1}),\qquad m-1\le i\le h,
$$
and take $u_{m-1}=u_m+d_{m-1}$, then $u_{i+1}=u_i+d_i$ from $m$ through $h-1$, and $u_{h+1}=u_h-d_h$. All parities match. The difference of two successive $d$'s has magnitude $W|b_i-b_{i+2}|$ throughout this bridge. The three slots at $j$ are bounded by $6W+3(2W+1)\le14W$.

Why the long ascent works on the wheel is an exact square calculation. Starting with label $s$ at $m$, the half-gap and label at displacement $r$ are
$$
 u_{m+r}\equiv r-1/2,\qquad q_{x+m+r}\equiv s-1+(r-1)^2\pmod W
 \qquad (0\le r\le W+1).
$$
No label vanishes at any wheel prime. At $h$ the half-gap has become $1/2$ and the label $s-1$, as required. The interior from $m+1$ to $h-1$ changes the half-gap residue from $1/2$ to $-1/2$ in $W-1$ steps. This length is minimal for those endpoints with an even number of signed unit increments modulo $W$: their sum is even and $-1\bmod W$.

### Both flank extensions

Continue outward separately on each side, starting after the central triple or the entire bridge including its two neighbors. When adding a slot $i$, let $v$ be the slot two steps inward. On low slots set
$$
 u_i=u_v+W(b_i-b_v).
$$
On high slots leave $u_i=u_v$ if the bit did not change. Otherwise raise by $W$ when $u_v<H$, lower by $W$ when $u_v\ge H$. All parities and residues persist. Each low rail stays in two values separated by $W$. Its lower value is positive. The initial high exceeds the maximum possible low: this follows from the two baselines in the first case, and from $d_{m-1},d_h\ge W+1$ in the second. Subsequent highs only climb until reaching $H$, then stay in $[H-W,H+W]$. The bridge has magnitude $O(W^2)$, so high and low never cross on the flanks.

Every new triple has its middle slot a strict extremum, giving $|d_{i+1}-d_i|=|u_{i+2}-u_i|$. This proves (1) up to both ends. The high slots reach their indicated range within $3L$ of $j$ on any long flank. Thus all but $O(L)$ slots lie on rails with the desired asymptotic sizes. At least one long flank exists. A high change there gives two top heights differing by $W$ and coprime to $W$, so their gcd is one. On row one, two adjacent $d_i$ differ by $W$ and are both $1\bmod W$, again giving gcd one. The entire second row has gcd $W$ by (1) and the mark at $j$.

All top heights are positive and all first differences are positive. Thus both remaining winner steps pay strictly positive amounts. Their sum is the winning top height minus $W$, at most $13W$. This estimate concerns the **integer** payments.

## 3. Joining the infinitely many blocks

Before each chosen block, use one free gap to specify its first label modulo $W$ as above, and modulo four as the corresponding true prime. The remaining labels through the block automatically have the desired residues. At every other free index $i$, request residue $1$ modulo the odd primorial through $c_0\log\log i$ and $p_i$ modulo four. In either free case choose the permitted label nearest $q_{i-1}+\log i$ once $i$ is sufficiently large. Its error is $O((\log i)^{c_0+o(1)})$ by CRT, so positivity holds. Before that threshold keep true primes.

Inside a block $\log i=\log x+O(\log\log x)$. Consecutive pairs of high and low slots outside the central $O(L)$ exceptions add $2\log x+o(\log x)$ to the label, while single increments are all $O(\log x)$. Even for a prefix ending inside the block the adverse central contribution is $O(L\log x)=o(x\log x)$. The separation of the blocks makes these errors summable up to rank $n$ with total $o(n\log n)$. Hence $q_n\sim n\log n$. The slack $c<c_0$ accounts for replacing $\log\log x$ or $\log\log i$ by $\log\log q_i$. This proves the infinite statement.

## A positive logarithmic transfer when motion is priced

**CONDITIONAL on attainment of the rightmost mod-four zero supremum.** There are absolute constants $\kappa>0,B$ and the following uniform inequality on actual primes. Consider **any** forward path from column $z$ at depth $a$ to column $x$ at depth $t\ge a$. Let $H_{\rm odd}$ count odd skipped siblings on this segment. Then
$$
 (z-x)+H_{\rm odd}\ \ge\
 \kappa\log\frac{t+1}{a+z+1}-B .
$$
On a winning segment one can replace $H_{\rm odd}$ by the drop in integer height. In particular the smallest possible winning source index at depth $t$ is $\gg\log t$ under this hypothesis, improving the [unconditional growth faster than $\log\log t$](GILBREATH-SOURCE-EXCEPTIONS.md#a-disjoint-decomposition-where-every-actual-tree-is-finite). For starts $a=0$, $z\le t^{1-\delta}$ and travel $z-x=o(\log t)$ this actually forces $\gg_\delta\log t$ odd skips.

Here is the [shared-checkpoint mechanism](../../../research/gilbreath_shared_dyadic_mismatch_checkpoints_20261214.md) with a fixed-ratio clock. Suppose the path stays in one column $y\le z$ from depth $k$ through $Rk$ and pays no odd sibling. All skipped entries at column $y+1$ from depth $k$ through $Rk-1$ are even. Their triangular binary Pascal transform implies that $D^k b$ vanishes at positions $y+1,\ldots,y+(R-1)k$. Put $v_i=(p_i-1)/2\bmod2$ on the global tape. Since $b=(1+S)v$, it follows that $(1+S)^{k+1}v$ vanishes on that strip. Multiplication by $(1+S)^{P-k-1}$ for the first dyadic $P\ge k+1$ makes $v$ exactly $P$-periodic on ranks $y+1$ through $y+Rk+1$.

By the [attained-edge theorem](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) the prime signs on $[X,CX]$ admit no period at most $cX/\log X$ for suitable fixed $C,c>0$ at large $X$. Take $X=D_0 k\log k$ with fixed $D_0>\max(2,4/c)$, then integer $R>2CD_0+2$. By prime counting for large $k\ge z+1$, the indicated primes lie strictly inside the periodic rank block and $P\le2k\le cX/\log X$. This contradiction forces a left step or an odd payment on every complete epoch. Use successive epochs with $k$ starting at $\max(a,z+1,k_0)$ for a fixed large threshold $k_0$, multiplying by $R$ each time. The epochs have disjoint steps and every left step costs one column. This proves the inequality. At a winning top source $s$, $H_{\rm odd}\le g_s=O(s+1)$ by the [short-interval input](GILBREATH-SOURCE-EXCEPTIONS.md). For $s<\sqrt t$ the inequality then gives $s\gg\log t$, and larger sources need no argument.

The opposite endpoint has a complementary [two-block Lucas XOR certificate](../../../research/gilbreath_two_block_lucas_xor_toll_certificate_20261214.md) in the prime-3 wall cone. For $n=t+1\ge98,399$ it gives **2,523 odd skips unconditionally** for paths from one of the newest 32 gaps. There, most steps move left and the motion term above can pay the entire estimate. The two methods constrain opposite ends of the same path problem. Neither bounds every moving origin in the middle.

## What actual consecutiveness restores

**PROVED on actual primes.** Each sufficiently large marked-size interval in this theorem has at least two **positive** payments on every route to a positive height above one, and some payment strictly after the first two steps. Indeed the [uniform prime gcd on cuts](GILBREATH-ROUTE-GCD.md) gives gcd one on row two and even through $c_1\log\log t$ for a suitable constant. The gcd of a cut equals the gcd of the terminal height and later skipped siblings. A terminal height above one cannot have only zero siblings from there. The initial payment is separate by positivity of prime half-gaps.

Thus this particular counterfeit fails the real-prime arithmetic test at the earliest possible row for its two-payment winner. The distinction persists even when every spatial bit and every knight probe is supplied. The countermodel does **not** preserve top integer heights, higher wheel correlations, or the absence of intervening primes. It rules out a deduction from the listed parity and size data alone. A proof using the ordered integer heights or deeper coprimality estimates remains open.

**FINITE-EXACT.** Run **python3 -B winner_board_tolls.py** in this directory. The [checker](winner_board_tolls.py) tests all odd binary apices of widths 3 through 10 with both uniform orientations and every reversed orientation fitting the bridge at $W=3$. It checks 2,040 uniform and 1,384 reversed lifts. It also computes the opening example, including equality of the sampled boards, and exercises saturated flanks in all four orientations on 8,000 actual prime-gap bits.
