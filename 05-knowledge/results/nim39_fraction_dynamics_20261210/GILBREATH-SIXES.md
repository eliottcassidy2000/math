# What the sixes force in the infinite Gilbreath triangle

Start the odd primes at $q_0=3$. The top row is $g_x=(q_{x+1}-q_x)/2$ and the later rows $A(t,x)$ take adjacent absolute differences. A raw six reads 3. Orange means $A\ge2$. The sharper conjecture $x\ge3t$ on all orange cells remains **OPEN**. The earlier [definition of the two wedges](GILBREATH-NESTED-STAIRCASES.md) explains the implication to Gilbreath.

![Actual paths from 113 to 127 and a forced disjoint-cover collision](gilbreath-prime-seams.png)

The winner is the strictly larger parent of a positive child. Ties produce zero. Vertices in each row can be ordered by their measured heights, collapsing ties to get a transitive tournament. Keep the locations and the losing sibling heights. Every winning path from source $s$ down to height $h$ pays exactly $g_s-h$. Forgetting the losing heights erases precisely the quantity needed for an upper bound.

## Three results about the infinite object

**1. Every long path pays.** For each fixed $\epsilon>0$, every block of at least $N^{7/12+\epsilon}$ of the first $N$ gaps has gcd one on every cut through $c_\epsilon\log\log N$. The gcd equals that of the terminal height and the list of payments along *any* route. For example a six cannot run losslessly through the whole interval. An independent [route chart](../../../research/gauss_gilbreath_zero_toll_divisibility_and_unimodular_route_charts_20261213.md) identifies the signed change of coordinates. The [prime proof](GILBREATH-ROUTE-GCD.md) uses runs of genuinely consecutive primes for small divisors and counts endpoint choices for large ones.

**2. The wall forces a second payment.** Put $n=t+1$. For any fixed $\delta>0$ and $x\le n^{1-\delta}$, an even terminal height forces an odd payment later than depth $n^b$ for any fixed $0<b<1$, for sufficiently large $n$. Splitting at $b=3/4$ leaves enough room for the gcd theorem to force a separate earlier payment. The [power-period argument](GILBREATH-POWER-PERIODS.md) uses the largest real parts of possible zeros of the character modulo four in both a lower bound over the whole window and an upper bound inside the first copy of a hypothetical period. It requires no hypothesis on where those zeros lie.

| Location of a sufficiently late orange | Necessary winning source in raw gap units |
|---|---|
| Anywhere with $0\le x\le Cn$ for fixed $C$ | At least 10. Equality forces the opening $5\to4\to3$ in half units and a single remaining unit payment. |
| $0\le x\le n^{1-\delta}$, fixed $0<\delta<1$ | At least 12. Either 12 or 14 must reach half-height 4 by depth four and then spend a nearly full power of the lifetime at half-height 3. |

The last condition gives a specific next target. For seeds 6 and 7 near the wall, the row immediately before the $4\to3$ step must contain an interval of length $n^{1-o(1)}$ constant at $1\bmod3$ including the pair $\{4,1\}$. Its depth is at most $n^{7/12+\epsilon}$. Through prime ten million the longest such marked interval anywhere was 20. The [test and its quantifiers](GILBREATH-POWER-PERIODS.md#a-raw-gap-of-at-least-ten-throughout-the-proposed-wedge) distinguish a necessary condition from the desired upper bound. Larger sources remain possible even if this obstruction is resolved.

**3. Every winner tree dies.** Positive descendants from a fixed source are finite. In fact the minimum possible source index at depth $t$ divided by $\log\log t$ tends to infinity. Yet large isolated gaps give entire finite Sierpiński patterns at arbitrarily high relative contrast. Thus any fixed number of steps can consume an arbitrarily small fraction of a real prime source. [Finite trees, the exceptional set and the prime impulse](GILBREATH-SOURCE-EXCEPTIONS.md) complement the [simultaneous early loss estimate for almost every source](GILBREATH-SIX-LOSS.md#almost-every-prime-source-pays-on-every-route). The missing estimate would control the remaining height along every path at a distance comparable to its starting column.

## Three readings of the finite contacts

**Prime arithmetic and Nim.** Both winners from $113\to127$ pay $2,1,0,0$, split along two free edges at $(24,4)$, and finish with two unit payments apiece. With that half-gap replaced by $H\ge6$, the straight reading is $H-5$. The turned reading is constant at 4 from $H=8$ onward. Its two parents eventually cancel the common $H$ coefficient because $4$ and $4$ share a binary bit, while the straight addresses $7$ and $0$ have no common bit. The [local prime wheel and exact response](GILBREATH-SIX-LOSS.md) explain why 7 is the distinguished admissible value with the observed flanks.

**Square sums and knight moves.** With closed-cell clearance from $x=t$ a local disjoint cover through prime 197 forces the tile containing both contacts to have width $15+L+R$ for independent endpoint bits. Its minimum knight path count is $8+LR$. Within budget eight, the three remaining choices match the three marked square-sum paths on 23 labels. Reflection about the sums $36$ and $49$ takes the common index 22 to 14 and 27, a shift of 13. The [all-width knight proof and reflection calculation](GILBREATH-SQUARE-KNIGHT.md) give the precise hypotheses under which the rank $28=T_7$ is unique.

**The signed 100 question.** At depth $t=7$ the shared shift $(t-1)^2+(t+1)^2$ is 100. Adding it to $(13,27)$ gives $(113,127)$. These pairs are also realized as counts of directed Hamiltonian paths before and after adding a marked tournament vertex with fixed comparisons. At least five old arcs must change, and five suffice. Allowing detours, the smallest possible maximum deviation from the gain 100 is 26. The [marked Chan–Pak certificate](GILBREATH-CHANPAK-100.md) separates this additive operation and its reverse from the earlier multiplicative signed-100 calculation. The count correspondence loses the timing of the zero payments. It cannot certify an arbitrary prime path.

## Why overlap matters

Requiring every tile to be a full input triangle makes a single sheet impossible even inside $x>t$. The first forced center collision on this line occurs by prime 1031. A stricter closed-square test fails by 1021. Under the conjectural orange slope 3, two alternating sheets suffice with full boundary clearance. The [exact real threshold](GILBREATH-DISJOINT-STAIRCASES.md) for centers is $1+\sqrt2$ for two sheets. See also the independent [two-slope analysis](../../../research/fermat_gilbreath_infinite_staircase_layer_budget_20261213.md) and [four-sheet finite result at the sharp boundary](../../../research/gilbreath_four_sharp_sheets_two_unit_sheets_20261213.md).

Even just the shallow sixes force almost every column into a merged piece wider than every fixed power of $\log N$ in a one-layer cover. This [rare-cut estimate](GILBREATH-RARE-CUTS.md) also handles growing thresholds. A [parallel clean-seam proof](../../../research/gilbreath-prime-clean-seams-superpolylogarithmic-sieve.md) treats the orange threshold by bounding deviations from a common gap. The winner trees give the disjoint alternative when full triangles are relaxed. None of the geometric obstructions is a counterexample to the conjectured orange slope.

All finite results have checkers beside their proofs. Rebuild the figure with `python3 -B plot_gilbreath_seams.py` using Matplotlib and NumPy. It uses only the calculated prime array.
