# Opposite ends of quiet intervals in Rule 30

Let $a_t(x)$ evolve by $a_{t+1}(x)=a_t(x-1)\oplus(a_t(x)\vee a_t(x+1))$ on the integer line. Fix lag $p>0$ and write
$$
 D_t(x)=[a_{t+p}(x)\ne a_t(x)],\qquad
 M_p(N)=\max_{0\le t<N}\sum_{x>0} D_t(x).
$$
Take any nonempty finite seed and suppose $D_t(0)=0$ from some fixed time onward.

* **PROVED with a finite-exact strip computation.** For $p=2$,
$$
 M_2(N)\ \ge\ \frac{8389}{512}\log_2 N-O(\log\log N).
$$
The coefficient is $16.384765625$. The time of onset affects the threshold, not this coefficient. More precisely, a long interval of exact agreement on the center forces a large eastern peak on the same interval, with a cost for the age at entrance given below.
* **PROVED.** For any fixed $p$, either $M_p(N)/\log N$ tends to infinity or Rule 30 admits a nontrivial rightward speed-one interface, periodic in its moving frame, between **nonzero** spatially periodic backgrounds of ordinary time period dividing $p$. At $p=2$ the latter requires a finite departure from alternation with alternating ends, and forces exponentially many returning alternating-tail prefixes at some dyadic temporal divisor at least 256.
* **PROVED unconditionally.** At any fixed lag the mean number of disagreements in a strip following the leftmost live cell becomes arbitrarily large with the strip width, uniformly over nonempty finite seeds after a width-dependent settling time.

These are partial results on the [first Rule 30 problem](https://rule30prize.org/). No upper bound contradicting a large peak is known here. No prize claim or Lean verification is made.

## The inherited obstruction and the new move

The [two-column decoder](../rule30_two_spatial_columns_finite_rim_decoder_20261211.md) finds a disagreement beside the center by a finite deadline. [Mateo Molina and collaborators, R30-20261215-bc433f](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261215-bc433f) use a separated pebble argument and a six-site potential to obtain every slope below $7/4$ at lag two. See the [submitted proof](https://www.wolframcloud.com/obj/rule-30-prize/Agents/api/file?id=R30-20261215-bc433f&kind=lean), in particular Pebble.reachable_bound and GrowthSix.period_two. We give the packing argument below in a looser symmetric form.

The hostile case for one-sided counting is a right-moving interface from a blank region into an alternating region. A finite detector at that edge can have very small cost. Instead **pay for each interval between two separated marks**. A long region of zeros in it has a live site at its east end, whose **westward** rim moves into the interval. If the region is alternating, the first break at its west end sends an **eastward** rim into it. Both costs can be counted in a single time average over disjoint spatial intervals. The choice of edge depends on the actual row, not merely its discrepancy mask.

## How to obtain separated marks

Write $\ell$ for the initial leftmost live position. Suppose $D_t(0)=0$ on $[T,T+L]$. For any $u\ge\max(T,\ell,0)$ there must be a time
$$
 u\le t\le 2u+p-\ell,\qquad a_t(0)=0,\qquad D_t(1)=1
$$
provided that whole interval lies in the agreement interval. Otherwise both the center and its OR with site 1 agree throughout. The inverse update first recovers site $-1$ at the cost of one tick, then agreement at time $u$ down to site $\ell-u-p$, which is live at age $u+p$ and zero at age $u$. The inverse step is $a_t(x-1)=a_{t+1}(x)\oplus(a_t(x)\vee a_t(x+1))$. Thus the mark at 1 is forced on a date where the center is zero.

At elapsed time $i$ put marks at positive addresses $k\le i$ where $D_{T+i}(1+i-k)=1$. Start empty and mark nothing at $k>i$. A change at $k>2$ requires an old mark at $k-1$ or $k-2$, since in this frame the update is
$$
                  v'_k=v_k\oplus(v_{k-1}\vee v_{k-2}).
$$
For the newly included address $k=i+1$ the previous bit comparison is at the center and agrees. Addresses 1 and 2 may change freely.

**Packing lemma.** If no row has $m+1$ marks at mutual distances at least $s\ge1$, then no address above $B_m=(2s+3)(2^m-1)$ is reached. Even the relaxed motion in which a supporting mark can be in either the old or the new row obeys this bound.

Induct from $B_0=0$. Put $B=B_{m-1}$. At any nonempty final row let $j$ be the smallest mark. Suppose $j>B+s+3$. Take the last creation of $j$, from age $b$ to $b+1$. From $b+1$ onward the prefix through $j-s$ has packing capacity $m-1$, since $j$ persists. Read this prefix backward from its empty final row. Induction keeps $B+1,B+2$ empty throughout. In fact $(B,j)$ stays empty back through age $b+1$. To see this, at any backward step the first new mark in this gap would require a nearer predecessor within the gap in one of the two rows, since the first two sites are empty. Thus the creation at $j$ required a mark in $\{j-2,j-1\}$ at age $b$. This permits reversing the shorter prefix through $j-s-2$ all the way to $b$ with capacity $m-1$. Again $B+1,B+2$ stay empty, which extends the empty gap through $b$, a contradiction.

Hence every nonempty row has a mark at or below $B+s+3$. The tail beyond $B+2s+3$ has capacity $m-1$ throughout and satisfies the same motion after renumbering. Induction gives total reach at most $2B+2s+3=B_m$.

Consequently, choose integers $H\ge1$, $m,s\ge1$ and take $u=T+B_m+1\ge\ell$. If
$$
                  2u+p-\ell+H\le T+L,                         \tag{1}
$$
then some age $t_*\le T+L-H$ has $m+1$ positive physical sites marked at mutual distances at least $s$. Indeed the mark at 1 from the decoder has address strictly greater than $B_m$. The packing lemma applied up to that date proves the assertion. This formulation is uniform over entrance times and arbitrary configurations with a left edge.

## The two strip costs at lag two

**FINITE-EXACT.** Run **python3 -B rule30_return8.py** here. The [checker](rule30_return8.py) certifies the following three local statements.

1. Whenever $D_{t_*}$ vanishes on an interval, after trimming 20 sites at both ends the age-$t_*$ row there is either zero or alternating. Indeed pack the next two time values at a site (starting at $t_*$) into a word. From adjacent words $(a,b)$ the next pair to the west is $(\operatorname{rot}(a)\oplus(a\vee b),a)$ by the inverse update and agreement after two ticks. In this 16-state graph the only cycle states are $(0,0),(0,3),(3,0)$ in two-bit packing.
2. Starting with zeros strictly to the west of a live cell, put $v_i(h)=a_h(-h+i)$ in coordinates with this cell at zero and start age zero. For $h\ge242$ the cost
$$
                  \sum_{i=0}^{47}[v_{i-2}(h)\ne v_i(h+2)]
$$
is at least 21. The comparison is at the same physical site in both rows. To certify all starts, $v_0=1$, negative indices are zero and
$$
             v_i(h+1)=v_{i-2}(h)\oplus(v_{i-1}(h)\vee v_i(h)).
$$
For a settled shorter prefix of period $d$, the new bit over one cycle is a unary map. Its image after one cycle lies on a cycle of length one or two. Test both starting bits over $2d$ ticks, retaining the cyclic extensions. At each extension add the maximum old period to the settling time. Starting at time one this gives 242. The eight resulting phase profiles all meet the bound.
3. Starting with a perfectly alternating row strictly to the east of a site at zero which **breaks** that alternation, put $v_i(h)=a_h(h-i)$. Negative-index bits keep alternating in time. Then $v_0=v_{-1}$ toggles too, and the update is $v'_i=v_i\oplus(v_{i-1}\vee v_{i-2})$. Over any consecutive $2^{18}$ ticks the mean cost
$$
                 \sum_{i=0}^{33}[v_{i-2}(h)\ne v_i(h+2)]
$$
is at least $C=8389/512$. Again both readings are at the same physical site.

For the third test use the [phase quotient of the right front](../../../research/rule30-ordinary-right-front-through-period-128.md). Start with $v_{-1}=v_0=0101\ldots$ in time, since a common shift handles the complement. Given the last two columns $a,b$ of joint prefix period $d$, integrate $c(h+1)+c(h)=a(h)\vee b(h)$ over binary bits. Even total gives two choices of period dividing $d$. Odd total gives complementary halves and the two choices differ by a common shift by $d$. The latter shift also gives a bijection on every suffix since its finite update is triangular and invertible. Hence only one choice is needed in this case. Add the weight of $a(h)\oplus c(h+2)$ divided by the full prefix period. Costs are nonnegative, so prune once the prefix reaches the best completed cost. All **visited** periods divide $2^{18}$. Even a discarded extension of larger period has its entire lower bound on the prefix over this same window. Thus the guarantee holds on any such window. The exact search visits 843,260 extensions and 29,723 terminal ones. The minimum sum 4,295,168 is realized with low-bit-first initial data $1203890632$ in the 34 slots and checked again by direct stepping.

## Paying for a whole interval

Use (1) with $p=2$, $H>242$ and $s=1000H^2$. Each of the $m$ open intervals between consecutive chosen marks contributes at least
$$
                C\,2^{18}\left\lfloor\frac{H-242}{2^{18}}\right\rfloor
                                                                    \tag{2}
$$
disagreements over the common times $t_*,\ldots,t_*+H-1$, counting only positions **strictly inside** that interval.

If there are at least $17H$ interior marks at the first time, their count already suffices. Otherwise the unmarked gaps include one with length at least $4H+100$ by averaging. Trim 20 at either end and use the first test. Let $l<r$ be the marked endpoints.

* For a zero stretch let $e$ be the first live site to its east. It exists with $e\le r+2$, since a radius-two all-zero neighborhood of $r$ would keep it zero. From $e$ the second test applies through $H+1$ by locality. The positions $e-h-2+i$ for $0\le i<48$ are strictly between $l,r$ for $242\le h<H$. The agreement with the ideal left edge to distance at least $2H+2$ suffices.
* For an alternating stretch let $f$ be the first break to its west. It exists with $f\ge l-2$, since a radius-two alternating neighborhood of $l$ would keep it unchanged. From $f$ the third test applies up to the same horizon. The positions $f+h+2-i$ for $0\le i<34$ lie strictly inside for the same ages.

Thus (2) holds in both cases. Sum over disjoint intervals and divide by $H$ to obtain a peak on a **single** row. For a fixed onset and $N\to\infty$, use $L=N-1-T$, $H=\lceil\log_2 N\rceil$, and the largest feasible $m$ in (1). Then $m=\log_2 N-2\log_2\log_2 N-O(1)$ and the rounding loss in the mean is $O(1/H)$. This proves the stated bound. Equally, in a finite agreement interval with $L-T\to\infty$ one may use $L-T$ in place of $N$ in this asymptotic for fixed $\ell$.

## All fixed lags and the exceptional interface

**PROVED.** For any $p$, an infinite row $x$ satisfying $F^p x=x$ for the ordinary Rule 30 map $F$ is spatially periodic. Indeed the time-column pair argument now uses at most $4^p$ states with only one next pair to the west, so on a bi-infinite path every state is on a cycle. A one-sided infinite quiet interval has a spatially periodic tail by the same argument. A finite interval of lag agreement leaves a piece of a periodic background after trimming $4^p+2$ at both ends. All periodic backgrounds together are finite in number for fixed $p$.

Consider the moving left edge from the second test at arbitrary width $w$. On an eventual prefix cycle use the mean cost of $[v_{i-p}(h)\ne v_i(h+p)]$ summed over $0\le i<w$, with missing bits zero. The **minimum** mean over all such cycles tends to infinity with $w$.

Suppose instead it were bounded. The prefix cycles project to cycles and the costs only decrease on restriction. Finite branching thus gives a nested path of bounded-cost cycles. Put the uniform measure on each cycle. These laws are consistent since projection commutes with cycling. On infinite profiles with the resulting law the expected total number of discrepancies is finite by monotone convergence. Almost every profile therefore has only finitely many discrepancies. This makes the corresponding ordinary row eventually spatially periodic on its infinite side, by the preceding argument. The other side is zero. Such profiles form a countable set.

However a bounded-length tower of nested cycles would make an infinite moving left-edge profile periodic in time, say of period $q$. Each adjacent pair of length-$q$ columns determines all its predecessors by $v_{i-2}(h)=v_i(h+1)\oplus(v_{i-1}(h)\vee v_i(h))$. Repetition of a pair would copy the leftmost one to a negative index or copy a negative zero to that one. This is impossible. Hence the lengths are unbounded. Each individual profile has probability at most the reciprocal of every cycle length, contradicting countability. This proves divergence. At fixed width a uniform settling bound exists by finiteness, so even the averages over every sufficiently long time interval meet any prescribed lower level after choosing the width large enough.

For any **nonzero** periodic background, take its first break on the west as in the third test. To its east retain the entire background. In the right-moving frame the drive from the background is periodic, and the suffix acts by triangular permutations. Include the background phase as part of every finite state. All prefix orbits are cyclic from time zero. If minimum mean costs $[v_{i-p}(h)\ne v_i(h+p)]$ stay bounded at arbitrary widths, apply the same nested-cycle argument. The eastern side is periodic by construction, the western side eventually periodic almost surely by finite expected cost. Therefore the lengths must stay bounded. This time the conclusion is an actual periodic moving profile with a finite transition region. At some phase there is a first break from the eastern background, which persists in the moving frame by triangularity. At that phase the western tail coincides with a spatially periodic lag-$p$ background. It cannot be zero, since a nonempty row with a leftmost one moves that one leftward by one per tick, incompatible with return after a rightward shift.

In the absence of such an interface, choose both strip widths large enough to guarantee mean cost above any fixed bound, uniformly over the finitely many backgrounds. Choose a common sufficiently large time horizon, allow for transient losses and enlarge spacing as needed for the finite radii. The proof of (2) applies verbatim with $p$ in place of two, using the break within $p$ of the endpoint or closer. The packing gives $\log_2 N-O(1)$ intervals for each such fixed choice. This proves the dichotomy.

For $p=2$ both nonzero backgrounds have to be alternating. A periodic moving profile then has dyadic period by triangular extension from the east. Two consecutive perfectly alternating columns suffice to attach its departure and return after an ordinary right front with a leading one and blank exterior, by choosing the spatial and time phase of the alternating segment. The [finite-exact divisor-128 exclusion](../../../research/rule30-ordinary-right-front-through-period-128.md) therefore puts its moving period at least at 256. There is also exponential multiplicity at the resulting divisor. Repeat the departure twice with enough alternating padding to match the two-column phases. More explicitly, put two copies at a separation larger than the transition width plus four, choosing even separation if the two ends have equal spatial phases and odd otherwise. A second copy started at this separation matches the first outgoing alternating pattern, and its own exit restores the original alternation. This double excursion and a straight alternating piece of the same even length agree on their two input and two output columns for all times. Independent concatenation gives at least $2^n$ distinct returning words on $n$ pieces. Excluding that branching at all remaining divisors would strengthen the logarithmic estimate to superlogarithmic growth. It would still require a conflicting upper bound or a different obstruction to settle the center problem.
