# When losses on different fours force a loss on one winner

**PROVED for integer tapes.** A single high input can feed arbitrarily many fours in a solid run. A different bound holds for fours in **separate** runs. Write $A(t,x)=(D^tg)_x$ for $Dv_i=|v_{i+1}-v_i|$. From any positive cell backtrack its actual winner, the larger parent. A payment is the smaller parent, whose height is subtracted. Count a payment as positive only if that height is positive.

Consider a $\{1,4\}$ interval on row $T$, numbering the initial cut as row zero. A run is a maximal consecutive group of fours in that interval. Put
$$
              C(T)=\max(1,2\lfloor\log_2(T+1)\rfloor).
$$
The following hold without any cap outside the specified interval.

1. From any **one fixed source** on row zero, paths with at most one positive payment can supply fours in at most $C(T)$ runs. This includes all descendants at four of a source of height five.
2. If more runs than that share one source of height $H$, at least one such path pays positively twice. Therefore $H\ge6$ and **every** one of those paths has lost at least two in total, including a preselected one. The number of payment dates can differ. The total loss $H-4$ cannot.
3. For **positive** top input and $T\ge1$, more than $2C(T-1)$ runs from one source force $H\ge7$ and thus a loss of at least three on each path from that source. The top step always pays positively and there are at most two children there. Apply the previous test to each child. In particular a top five supplies just one run since after its first step it has no remaining payment to make.
4. More generally choose one actual four from each of $R$ runs. For each, record the child cell at its **penultimate positive payment**, using its initial source if it made fewer than two payments. At least $\lceil R/C(T)\rceil$ different cells must be recorded. Indeed all representatives recorded at the same cell have at most one further positive payment from that common source. If the cell is at time $j$ its capacity is only $C(T-j)$.

These are statements about genealogy of actual comparisons, without attributing independence to the four-runs. They work also for a common positive even terminal height in place of four and intervening odd sites in place of ones.

## The low bit of the intervening run

Suppose two positive even terminal cells at $x$ and $y=x+a+1$ have $a\ge1$ consecutive odd cells between them. Put $k=2^{\nu_2(a)}=a\mathbin{\&}(-a)$. If $k>T$, their initial supports are disjoint. Otherwise **one of these two actual winners must pay an odd amount during the last $k$ steps**.

In fact let $b$ be row $T-k$ modulo two. The terminal parity is $b_i\oplus b_{i+k}$ by the dyadic Pascal rule. Summing on $x+1,x+1+k,\ldots,y-k$ gives
$$
                            b_{x+1}\oplus b_y=1 ,
$$
since $a/k$ is odd. Both addresses are in the respective endpoint cones. An even winner with no odd payments over that interval would have an entirely even supporting word there, by the [route gcd identity](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes). The nonzero bit even identifies a side that must pay. This localizes the [prime run reset](GILBREATH-PRIME-RUNS.md) without imposing a single global reset time.

There is a weaker form for endpoints separated by *any* segment containing an odd cell. Put $k=y-x-1$. If the initial source is shared, $k<T$. If neither paid oddly in those last $k$ steps, their two length-$(k+1)$ even supporting intervals would touch and force the entire intervening segment even. This version works when we select a subset of the runs. It is essential when grouping by penultimate payment.

## Two exits and a doubling condition

Fix the common source at column $s$ with height $H$. If $H=4$ the paths are unpaid. Each terminal supporting interval then consists of multiples of four, and two such intervals overlap at $s$. This prohibits an intervening 1. For $H>4$ any path under consideration must have exactly one positive payment of size $H-4$.

Take the maximal interval $[L,R]$ around $s$ of entries divisible by $H$ on the initial cut. At a positive payment creating a four at time $j$ and column $u$, the preceding unpaid part is wholly supported inside this core. Indeed the winning parent has height $H$ and all its skipped siblings have been zero, so the [route gcd identity](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes) applies. Exactly one new top gap is now attached. It must lie outside the core, or the new height would also be divisible by $H$. Thus one of two equalities is necessary:
$$
                   u=L-1,\qquad\text{or}\qquad u+j=R+1.              \tag{1}
$$
These are the two physical exits used in the incoming [collar calculation](../../../research/gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md). Here the core is taken on the **actual earlier cut**, where zeros are allowed. The source itself determines the modulus. A residue alone cannot tell whether this was the winning comparison.

For a terminal at column $z$ the age since that payment is $T-j$. On the first ray in (1) put $\delta=L-1-z$, and on the second put $\delta=z-(R+1-T)$. Then
$$
                        0\le\delta\le T-j\le T-1 .
$$
Take one representative from each run reached on a fixed ray, and sort by increasing $\delta$. Two successive distances $d<e$ correspond to columns separated by $e-d$, with an odd site between them. The weaker reset bound forces one of their single payments in the last $e-d-1$ steps. Its age is at least $d$ and strictly less than $e-d-1$. Therefore
$$
                         e+2\ge2(d+2).                               \tag{2}
$$
The positive numbers $\delta+2$ start at no less than two, at least double and never exceed $T+1$. Each ray supplies at most $\lfloor\log_2(T+1)\rfloor$ representatives. This proves all four assertions. If $H$ is even, a single payment of size $H-4$ is even, so in fact only one run can be reached across both rays.

For consecutive runs pick their facing endpoints. When both paths use the same ray, (2) strengthens to $d<2^{\nu_2(a)}$ by the first reset test. In particular one cannot freely arrange the long gaps in a dyadic packing. Conversely the tape $(1,0,5,1,1)$ has second row $(4,1,4)$, with both fours from that five. Positivity on the original top or another restriction really is needed to assert that every run uses a different source.

## Quantitative consequence for a putative prime six

Consider the [switch rank theorem](GILBREATH-SWITCH-RANK.md) with just one odd stage, whose positive base at row $T$ is $\{1,4\}$. This is the relevant stage if the actual path has successive stage heights $5,4,3,2$ and that middle word uses only the indicated two heights. At least 4,095 four-runs occur. The selected winner passes through a specific four before producing the three. If **all the runs share that four's original source**, choosing representatives including that four gives the following consequences.

* A positive top five is impossible, regardless of depth.
* For $T\le 2^{1023}$, a positive top six is impossible too, since $2C(T-1)\le4092$. Thus on the selected winner at least three units have already gone before the $4\to3$ payment, and at least four through it. This is a finite range in depth, despite its size.
* For $T<2^{64}$ there are at least 32 different penultimate cells or sources. The same argument applies separately to a group of runs whose paths have merged at a later cut, replacing $T$ by the remaining time.

These are implications **under the stated merger and stage conditions**. With several sources the most expensive path can belong to a different group. Even within one group, many earlier positive payments can feed distinct penultimate cells. The argument neither forces all the runs into one group nor rules out an origin of larger height. This is why it does not prove Gilbreath.

**FINITE-EXACT.** Run `python3 -B gilbreath_exit_mergers.py` here. The [checker](gilbreath_exit_mergers.py) tests all words of lengths 2 through 7 over $0,\ldots,4$, lengths 3 through 8 over $\{0,1,4,5\}$, 3,000 seeded words of length 25 over $0,\ldots,12$ and the two-ray example. Across 188,011 trials it checks 119,412 low-bit obligations, 447,893 one-payment histories and the dyadic spacing of groups with the same penultimate cell. Both endpoints paid oddly on 8,761 of the low-bit tests. The tests include zero entries, so the strict first-step deduction is used only on positive tops.
