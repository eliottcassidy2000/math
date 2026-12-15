# Routes from consecutive prime gaps to the wall

**OPEN.** Gilbreath asks for a 1 at the left of every noninitial absolute-difference row of the primes. Write $p_0=3,p_1=5,\ldots$ for the odd primes, $g_i=(p_{i+1}-p_i)/2$ and $A(t,x)=(D^t g)_x$ with $Dv_i=|v_i-v_{i+1}|$. The [wall reduction](GILBREATH-BOUNDARY-FRONT.md) is exactly $A(t,0)\le1$ at every depth. The proposed stronger staircase requires $x\ge3t$ whenever $A(t,x)\ge2$. The wall can be studied separately.

## Where the most information survives

The closest starting mechanisms were the [gcd of a whole route](GILBREATH-ROUTE-GCD.md), [the first row of each maximum](GILBREATH-MAXIMUM-CUTS.md), and [the cost of odd turns](GILBREATH-TURN-RANK.md). A [synthetic growing wheel](GILBREATH-DYNAMIC-BREAKS.md) already beats abundant short-shift mismatches. The near miss is treating a turn beside zero as a payment. An odd retained parent can change direction for free. Two useful pieces of additional data are the **last entirely positive row** of a given cone and the **remaining interval of possible starting heights** after each inverse fold.

### From an endpoint to many positive rows

1. [Forecast the last one](GILBREATH-FIRST-FAILURE.md). Under prior safety compute the most recent index $s<n$ with odd wall value by Pascal parity and put $u=n-s$. Exactly $A(n,0)=|1-A(s,u)|$. Thus a first failure requires $X=A(s,u)\ge3$. Under a cap of three a single 1 or 2 anywhere on a supporting cut of $X$ excludes that failure.
2. [Find a positive witness](GILBREATH-POSITIVE-RECORDS.md). The difference gcd of the last fully positive supporting row before any noninitial apex equals the apex. One can instead test earlier positive rows for a large difference gcd and an odd normalized Pascal read. The parity filter matters even on three input sites.
3. [Follow the successive maxima](GILBREATH-CHAINS.md). Return to a maximum of the selected row and repeat. The triangular regions have disjoint time interiors. Their durations sum to the full depth and their height ratios telescope. The independent integer coordinates are exactly one top anchor and the differences from the selected maxima. For fixed comparisons the simultaneous congruence conditions have index $\prod q_i^{d_i}$.
4. [Keep the parity information across all the intervals](GILBREATH-CHAIN-RANK.md). Small dyadic extensions together cost at most four dimensions of rank per stage. Large extensions share residue classes regardless of their size. For any wall target of height at least two from depth 268,599,296 onward, every chain has at least **2,048 minority sites**, summed over its positive intervals. At least **1,664** are in stages ending after depth 50,331,648. This uses the existing exact rank panel. At a first failure use this result directly on the wall cone, since the forecast column $u$ can exceed the panel range.
5. [Take an infinite limit](GILBREATH-CHAIN-LIMIT.md). Bounded minority counts along arbitrarily long prefixes would force disagreements at some fixed dyadic lag of the prime signs to have density zero. This conclusion uses [Maynard's prime strings](https://arxiv.org/pdf/1405.2593#page=3) after projecting out the horizontal masks. It leaves a precise arithmetic question even without larger numerical panels.

The prime-side tests are complementary. The [adjacent-split proof](GILBREATH-SPLIT-ENTROPY.md) gives many escapes from a small catalog of ordinary heights through depth $1.01\log_2\log X$ on the prime windows specified there. A neighboring sign switch forces a loss in the available interval lengths. [Projection over unknown inputs](GILBREATH-ROBUST.md) retains the obstruction with a fixed positive fraction of insertions, deletions or arbitrarily large substitutions. The [growing-depth tests](GILBREATH-GROWING-CUTS.md) go much deeper for even divisors. The [prime-run test](GILBREATH-PRIME-RUNS.md) forces odd payments in separate residue classes at dyadic drop times under its linear-window and height hypotheses. Multiple winners can share an earlier loss.

## Which losses transfer when ancestors merge

The [dyadic spike](GILBREATH-MERGED-SPIKE.md) gives first failures on synthetic tapes where arbitrarily many minority fours come from one five. There is only one switch. At cap five the [sharp bound for a solid run](GILBREATH-SOLID-MERGERS.md) is one source per $2^{\lfloor\log_2(T+1)\rfloor}$ fours, rounded up. A submask contribution to Pascal parity can come from a different four than the comparison winner.

On actual prime half-gaps keep the **larger parent** at every step, including the choice of pivot in every positive row. Take a target of height at least two at $0\le x\le16,384$ and depth $\ge268,599,296$. The following results apply to this same chain.

1. [Interpolate the switches](GILBREATH-SWITCH-RANK.md). At least 2,731 changes of parity occur across the positive bases. If a single odd stage supplies the full rank, it needs at least 8,190 switch residues. On a $\{1,4\}$ base that means at least 4,095 separate four-runs.
2. [Use the low bit of each intervening length](GILBREATH-EXIT-MERGERS.md). At length $a$ the clock is $a\mathbin{\&}(-a)$. If it fits in the history, one of the facing winners must pay oddly within that clock. [Pair the switch masks](GILBREATH-PAIRED-MASKS.md) to see how many such tests are necessary. At most two of those forced tests can charge the same payment cell.
3. [Separate low sources](GILBREATH-LOW-ORIGIN-RUNS.md). Suppose this winner has a $\{1,4\}\to\{0,3\}$ stage ending at three. From base time $T\ge4$, even one other run sharing the winning four's source forces a loss of at least five through three. If all boundary fours have sources at most seven, they need at least 5,460 different top sites, or 4,094 at the two exceptional depths. Disjointness follows from the divisibility of entire supporting intervals after the last payment.
4. [Track two consecutive exits](GILBREATH-DOUBLE-EXIT.md). With two positive payments left, a common source supplies only $O(\log^2(T+2))$ runs, uniformly in its height. For a complete merger the stronger [physical block bound](GILBREATH-SWITCH-BLOCKS.md) forces $T\ge134,135,807$ even without limiting the payments or the height. In particular the earlier height-eight exclusion for $T\le84,000,000$ is subsumed. Individual groups still obey the exit bounds.

## The third exit and all later exits

**PROVED.** [Encode the actual winners by decreasing binary scales](GILBREATH-EXIT-PACKING.md). For $n=\lceil\log_2(T+1)\rceil$, one source higher than four can supply at most
$$
                 \frac17\sum_{j=1}^k14^j\binom nj
$$
separate four-runs by paths paying positively at most $k$ times. In fact all sources from one interval of multiples of the same $q>4$ share this budget. Each recorded scale uses a real payment on the encoded winner. A positive fraction in the exponent of $T$ for the number of runs from a **single** source forces a logarithmic loss on every four from it. The short-interval version also works for completely unrelated sources.

* [Actual prime payments](GILBREATH-SPARSE-PAYMENTS.md). From depth $\lfloor\log_2\log N\rfloor$ onward, in any one row of the first $N$ prime half-gaps, at most $N(\log N)^{-1/5}$ separated representatives pay on at most $(\log\log N)/4$ dates, for sufficiently large $N$. The paid Nim weight gives a stronger exceptional-set estimate at its own threshold.
* [Disjoint supporting triangles](GILBREATH-TRANSLATED-STAGE.md). For a bounded final column and sufficiently early start of the last odd stage, prime markers force $n^{13/15-\epsilon}$ disjoint switch triangles up to a constant factor, where here $n$ is the final depth. The proof uses the inherited analytic inputs including the cited preprint there.
* [Winners that stay at three](GILBREATH-LIVE-SWITCHES.md). For a long $\{1,4\}$ interval in the stated near-origin range and suitable binary masks, polynomially many runs supply actual threes that persist to a specified later row. Every four in each such run pays on more than $\lfloor\log_2(T+1)\rfloor/64$ dates. Actual ancestry and submask support are counted separately.
* [A sharp lower example](GILBREATH-ONE-EXIT-LOWER.md). One five can supply $(1-o(1))\log_2 T$ separate four-runs, each paying just once before the transition to three. The [positive lift through any odd wheel](GILBREATH-WHEEL-LIFT.md) gives an entire positive stage ending at three with four paid dates and paid Nim weight six. The labels pass the stipulated residue tests but are not asserted to be consecutive primes.

**OPEN.** Large origins can afford losses and the selected apex can still trace to an exceptional branch. The number of paid dates need not agree on paths with equal total loss. A sufficient next step would be to exclude all low-loss candidates in the actual backward cone of the chosen endpoint, or to rule out the stage by its length. None of the counting results proves safety of the wall.

## What survives on the exceptional wall winner

Suppose $n$ is a first failure of height $h$. At the last earlier one $s$, the selected path goes through $X=h+1$ in column $u=n-s$ and then pays one at $s+1$. The following results concern that path or its exact support.

* [Four dates](GILBREATH-FOUR-DATES.md). Actual primes exclude the long silence after dates 1 and 2 in the wheel lift near the wall. With exactly four payments and total paid Nim weight at most six, only $O((\log N)^6)$ arrivals through depth $N$ of this form can occur. Counting these candidates cannot settle the first one.
* [Odd wall clock](GILBREATH-ODD-WALL-CLOCK.md). For odd $h$, a second odd payment before $s+1$ occurs later than $n^{1-\delta}$ for every fixed $\delta>0$ at sufficiently large $n$. This is separate from two early payments. If the first two are at 1 and 2, there must be at least **five**.
* [Disjoint supports through power depths](GILBREATH-CUT-PACKING.md). At every $d\le n^\alpha$, $\alpha<1$ fixed, the support of $X$ contains a growing number of separated parity switches. The unconditional proof combines a shrinking-window result with [dyadic rank in power bands](GILBREATH-RANK-BANDS.md) under its stated spectral hypothesis and a [two-factor Pascal identity](GILBREATH-ODD-SUPPORT.md). For even $h$ a late arrival through a strip of multiples of $X$ also faces the [binary prefix and moving zero constraints](GILBREATH-BINARY-PREFIX.md).
* [Retimed first failures](GILBREATH-RETIMED-SIX.md). Synthetic tapes retain weights $1,1,2,2$, many disjoint supports and nearly linearly many unpaid turns. One inverse construction [passes arbitrary odd wheels](GILBREATH-RETIMED-WHEEL.md). Another makes the selected switch [the only one to escape date three](GILBREATH-SOLE-SWITCH.md). Consecutive primes exclude both full constructions through the scarcity of zeros on a fixed shallow row.

### Locate the one switch, then charge its own turns

1. [Recover the last payment date](GILBREATH-ODD-PARENT.md). On any supporting cut there is a lower bound on the last payment date that is exact for zero or one payment. To test $1,2,k,s+1$ with a unit drop from four to three, start on row two. Follow the odd parents back from $X$. The neighboring interval along the first straight segment must have gcd four. Dividing by four and taking the binary Pascal transform gives the unique $k$ and the switch column. **FINITE-EXACT** on the prime gaps through $10^9$, the latest such switch in any column is at 13. The deepest surviving three on this schedule is at 20, or 16 when starting at six.
2. [Charge departures from dyadic blocks](GILBREATH-ALIGNED-LOSS.md). The original 484-switch path would need eight distinct pairs of time and column residues outside its common pair modulo 16. At depth 268,599,296 or later every wall winner paying on at most four dates must use both directions on at least 2,730 disjoint groups of 16,384 steps. Even with growing errors in time and position, a bounded number of the specified neighborhoods for all free odd turns forces unbounded paid Nim weight on actual primes. [Repeated direction words](GILBREATH-PATH-BLOCKS.md) force many distinct odd payments under the attained-edge hypothesis. [Automatic directions](GILBREATH-AUTOMATIC-PATHS.md), including Thue–Morse, are excluded unconditionally for bounded late paid weight under the stated counting condition.
3. [Reduce an even failure to a surviving three](GILBREATH-TERNARY-STRIP.md). On the final constant stretch one may lower the marked height to three and preserve the winner's directions and payments below the cut. The viable prefixes have $3^{u-1}$ integer states and $2^u-1$ distinguishable parity states. The final visit of the associated binary walk must be new. This replacement does not recover a prime lift.
4. [Isolate a source of six](GILBREATH-SINGLE-BRANCH.md). Synthetic first failures with four unit payments and paid weight six can require every other switch to pay on an arbitrarily long initial interval. A separate [four-unit construction on any fixed wheel](GILBREATH-MINIMUM-FOUR.md) attains the final strip but fails early safety. The two examples have different quantifiers.

**OPEN.** At an even first failure through three an unrestricted winner might turn often at odd height beside zero, with irregular dates and positions. Even removing the four-payment case would leave other budgets. The unresolved step is to force enough actual integer loss on that one route relative to its source.

## Which estimates would suffice

For a positive interval of span $d$ let $M$ be its maximum and $q\ge3$ its difference gcd. Keep only odd normalized Pascal reads. On the first $N$ prime half-gaps the estimate
$$
 \max d\left(\frac{M}{M-q}\right)^{1/5}\le N^{17/30+o(1)}
$$
would force cap two by $N^{74/75+o(1)}$ via the [height graph](GILBREATH-CHAINS.md). The inherited gap-bit mismatch then excludes a sufficiently late nonbinary wall. The power-saving estimate is **OPEN**. Even an asymptotic proof needs an effective initial range to conclude safety at all depths. The hardest inexpensive losses are $M=q+1$ with positive bases in $\{1,q+1\}$, particularly $\{1,4\}$ before a raw six. A single small odd divisor with unrestricted lifts also escapes the height catalog.

| Candidate shortcut | Decisive example or boundary |
|---|---|
| Charge only the largest duration divided by its relative loss | [The spike construction](GILBREATH-CHAINS.md) attains the full harmonic sum. |
| Count mismatches at all small shifts and ensure primitive wide cuts | [The Thue–Morse cascade](GILBREATH-CASCADE.md) achieves both on synthetic tapes with a logarithmic maximum and ends at three. |
| Add robust ordinary-height tests and a growing wheel | [The repeating block](GILBREATH-REPEATING-BLOCK.md) passes these together with early gcd checks and ends above two. It fails the prime mismatch test. |
| Infer payments along one path from all the high sites | The [rank bound](GILBREATH-CHAIN-RANK.md) counts distinct cells. Their earlier cones may intersect. |

These examples rule out the indicated shortcuts separately. Neither construction is asserted to satisfy the union of the prime hypotheses. The most useful remaining problem is to bound how much time a chain can spend on two-level intervals when their extra maxima keep tracing back to the same input gaps.

## Geometry and finite checks

**FINITE-EXACT.** On the first $2^{24}$ prime gaps from 3, the four contacts of $x=3t+h-2$ for $h=A(t,x)\ge2$ are $(x,t,h)=(21,7,2),(22,7,3),(23,7,4),(24,8,2)$. A second proposed bound $ht<x+t$ has largest observed ratio $14/15$. Both are [open at infinite depth](GILBREATH-POSITIVE-RECORDS.md#two-geometric-conjectures-and-the-four-contacts). For the wall alone one marker at $(229,24)$ settles all depths 253 through 16,777,215 under the finite verified cap and forecast.

Run the following from this folder with Python and NumPy. The individual notes specify the universes and the exact assertions. The finite entropy inequality uses rational arithmetic.

~~~sh
set -e
for test in gilbreath_first_failure.py gilbreath_positive_records.py \
            gilbreath_chains.py gilbreath_chain_rank.py gilbreath_cascade.py \
            gilbreath_split_entropy.py gilbreath_prime_runs.py \
            gilbreath_merged_spike.py gilbreath_solid_mergers.py \
            gilbreath_switch_rank.py gilbreath_exit_mergers.py \
            gilbreath_low_origin_runs.py gilbreath_paired_masks.py \
            gilbreath_double_exit.py gilbreath_exit_packing.py \
            gilbreath_one_exit_lower.py gilbreath_switch_blocks.py \
            gilbreath_live_switches.py gilbreath_wheel_lift.py \
            gilbreath_weight_six.py gilbreath_retimed_wheel.py \
            gilbreath_single_cheap_switch.py gilbreath_ternary_strip.py \
            gilbreath_single_branch.py gilbreath_odd_parent.py
do
    python3 -B "$test"
done
~~~
