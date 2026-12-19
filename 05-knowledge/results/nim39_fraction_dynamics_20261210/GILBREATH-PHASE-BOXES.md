# How far three unpaid turns must separate on one prime winner

**PROVED with the prime inputs in [three windows](GILBREATH-THREE-WINDOWS.md).** The turns cannot reuse just two small boxes of positions and dates on a dyadic grid, however often they wind around it. For a late first failure of height two coming from a six, the following holds.

Fix $17/30<\alpha<\beta<1$. For **every** power of two $B\ge n^\beta$ there are three actual unpaid turns at height three before the final payment, each after $n^\alpha$, such that each pair $i,j$ satisfies
$$
       \max\{|i-j|_B,|v_i-v_j|_B\}\ge n^\alpha .                 \tag{1}
$$
Here $|\cdot|_B$ is circular distance from zero and $v_j$ is the rightmost gap index on the winner at time $j$. In particular the dates are also this far apart in ordinary time since the endpoint travels at speed at most one. One can equally use the left endpoint by changing the constant or slightly increasing $\alpha$. This does **not** assert three different *date residues alone*. We give a separate restriction on those below.

There is a fourth turn with the same separations except possibly on a set sparse in every sufficiently long arithmetic progression of endpoints. All statements about a first failure are necessary conditions. There is no known reason the first failure could not hit the exceptional set.

## The cover and its weight

Use the usual prime-3 half-gap triangle. At $W_n$ take **any** path back to the top. The [delayed interpolation](GILBREATH-PATH-BLOCKS.md#a-deterministic-rank-bound) writes the prime labels $f_i=(p_i-1)/2\bmod2$, $0\le i\le n$, as a constant plus
$$
           \bigoplus_{j=1}^n a_j P_j(v_j-i),\qquad
           P_m(y)=[(y\mathbin{\&}m)=m].
$$
Here $a_j$ is the skipped parity XOR the indicator of a change of direction at odd height, with virtual next direction zero. A positive payment and a turn can cancel.

In this section allow **any** $0<\alpha<\beta<1$. Let $D$ be the least dyadic integer at least $n^\alpha$. A box consists of the dates with
$$
    (j,v_j)\equiv(r+a,c+b)\pmod B,\qquad 0\le a,b<D,
    \quad 0\le r,c<B .
$$
Both intervals may wrap. Each box may choose **its own** dyadic $B\ge n^\beta$. Set
$$
   q=\left\lfloor\frac{r+D-1}{2D}\right\rfloor,\qquad
   M=q\mathbin{\&}(q-1),\qquad
   \text{cost}=1+w(M),
$$
where $w$ counts binary runs of ones, with $M=0$ at $q=0$.

**Cover theorem.** Cover all active dates $j\ge D$ by boxes. Erase any three boxes from the bill. The minimum remaining total cost tends to infinity uniformly in the path, moduli and covers. In particular one can erase a box containing an unbounded number of disjoint time windows. If the rightmost mod-four zero is attained, even the **number** of boxes diverges. This sharpens the use of date residue zero in [aligned loss](GILBREATH-ALIGNED-LOSS.md#allow-errors-and-many-different-direction-words).

### One box leaves a single unrestricted mask

Suppose a bounded remaining bill suffices on a sequence. Assign each active date to one covering box. Only boundedly many boxes are used. Work on prime ranks in a smaller fixed power band $[n^a,n^b]$, $\alpha<a<b<\beta$. We may choose its endpoints so that for every box all numbers $c+b'-i$, $0\le b'<D$, have one fixed quotient by $B$ throughout the band. Indeed $i<B$, and the only possible change above $D$ is in $[c,c+D]$. Finitely many such intervals cannot meet every fixed subband with separated exponents. This also deals with a wrapped endpoint interval by using the lift $c+b'$.

Lucas splitting now gives a constant high factor for each date, times
$$
                         P_{(r+a')\bmod B}(c+b'-i).
$$
The high factor may vary with the date. If the order wrapped the remaining term has period dividing $D$. Otherwise Vandermonde, **after shifting to the lower endpoint of the box**, gives
$$
   P_{r+a'}(c+b'-i)
       =\bigoplus_{z=0}^{\min(b',r+a')}
         \binom{b'}z P_{r+a'-z}(c-i)\pmod2 .
$$
All resulting orders are between $\max(0,r-D+1)$ and $r+D-1$. On division by $2D$ their quotients are just $q$ or $q-1$, omitting negative values. Both contain $M$. The remaining part of either quotient has at most one one-run. Thus an entire box uses just $P_{2DM}(c-i)$, at most two extra run tests, and arbitrary low words of period $2D$. This argument allows overlaps, repeated dates in the residue square, and arbitrary cancellations of the high factors. Simply treating the high factor as constant **across dates** would fail.

The non-erased boxes cost boundedly many runs altogether. For each run avoid its period and the first representatives of its two boundaries on a smaller power band, as in [the visible-mask argument](GILBREATH-VISIBLE-MASKS.md#a-stronger-weight-for-all-paths). Then the test is constant or has a common low dyadic period below that band. Do the same for the two extra runs per erased box. The result is a function of a low periodic word and at most three arbitrary translated Lucas masks. The [surviving arc exclusion](GILBREATH-SURVIVING-ARC.md) rules this out for an unattained edge. At an attained edge use [rank bands](GILBREATH-RANK-BANDS.md) instead. For boundedly many boxes even without a weight bound there are boundedly many masks. On aligned rows above the low cutoff a translated mask has at most four possible row words, from the single borrow. This contradicts arbitrarily many distinct rows there.

## Allowing the final read in addition to three boxes

Let $s<n$ be the last earlier odd wall reading, $u=n-s$. Take any path to $X=A(s,u)$ and continue by adding on the left to $W_n$. There is exactly one active date above $s$, namely $s+1$, with term $P_{s+1}(n-i)$. This is the [last-read identity](GILBREATH-VISIBLE-MASKS.md#what-the-endpoint-is-obliged-to-show). It holds even before imposing a winner or earlier safety.

For fixed $K$ call an endpoint exceptional if some such path has a cover up to $s$ of remaining cost at most $K$ **after three erasures**, ignoring the final date altogether. Along any sequence of these endpoints,
$$
     u\ge n^{\beta-o(1)},\qquad
     (s+1)\mathbin{\&}(u-1)\le n^{\alpha+o(1)}.                \tag{2}
$$
Also $s+1$ needs unboundedly many one-runs in every fixed power band strictly between $\alpha$ and $\beta$. Indeed, on any such band where the final term is low periodic, carry out the box reduction inside that band. This leaves only the three erased masks and gives the preceding contradiction. The final mask vanishes at ranks $i>u-1$ up to $n$, and bounded run counts also give a low periodic subband. A shared bit of value above $n^{\alpha+\epsilon}$ in (2) gives such a band below that bit by [the first visible rank formula (3)](GILBREATH-VISIBLE-MASKS.md#a-collision-of-two-one-bits-hides-all-lower-tests). This proves (2).

**Progressions.** In any arithmetic progression of $\lfloor N^\theta\rfloor$ positive dates in $[N,2N]$, with $1+\alpha-\beta<\theta\le1$, the exceptional count is $o(N^\theta)$ uniformly in the start and positive step. Choose $\alpha<\theta'<\beta+\theta-1$. Groups of $\lfloor N^{\theta'}\rfloor$ consecutive progression entries span $O(N^{1+\theta'-\theta})$, smaller than every exceptional $u$. Hence only one $s$ occurs among exceptions in each group. Pass to a subsequence where the two-part of the step is $N^{\delta+o(1)}$, $0\le\delta\le1-\theta$. In a band
$$
            \max(\alpha,\delta)<a<b<\delta+\theta'<\beta
$$
the fixed $s+1$ has $k\to\infty$ set bits. All must be absent in $u-1$. Periods in progression index of length $N^{b-\delta+o(1)}$ enumerate all residues above the fixed low digits modulo the least dyadic power larger than $N^b$. Only fraction $2^{-k}$ pass. Partial periods and the final short group are negligible. This is a statement on all endpoints admitting the cheap path, without a probability model for the first failure.

## Back to the same winning three

In the six-to-two case use the [primitive cut with exponent 17/30](GILBREATH-FOUR-DATES.md#a-forced-payment-on-this-winner), including its cited analytic inputs. The final unit at $s+1$ is separate. Of the other three units at least one is paid at 1 and some positive amount after the logarithmic cut and by $U=\lceil(n+1)^{17/30+\epsilon}\rceil$. If there are two dates before the final unit, this is all of them. With three, all are units, and height five after date 1 cannot persist through the logarithmic cut by [the small-prime obstruction](GILBREATH-FOUR-DATES.md#what-a-delayed-second-payment-costs-in-height). Thus all three units have been paid by $U$. Choose $17/30+\epsilon<\alpha$. Every active read in $[D,s]$ is exactly a turn at three beside zero.

Erase the final date by one box. If two further boxes sufficed for these turns the remaining cost would be zero. Select turns greedily, covering the radius-$n^\alpha$ neighborhood of each chosen pair by a box, applying the theorem with a slightly larger exponent to absorb the factor two. This proves (1). With three boxes available before the final read the same proof gives four turns off the exceptional set. For this last assertion increase $\alpha$ within the strict progression inequality as well.

**Dates alone.** If $2\beta>1+\alpha$, the free turns after $D$ through $s$ cannot all lie in *one* circular interval of $D$ dates modulo $B$. Between successive turns the right endpoint moves either zero steps or the full time difference. Lift the date residues into that one interval. Within each visit their total variation is at most $D$, and jumps between visits cost at most $D$ each. Thus all endpoint residues stay within $2D(\lfloor n/B\rfloor+2)$ of the first, which fits in a box with exponent strictly between $1+\alpha-\beta$ and $\beta$. Together with the final date this contradicts the cover theorem. If we allow one more ordinary interval of $D$ exceptional dates, the same argument on either side uses two boxes, and the exceptional interval uses one by unit speed. Hence this relaxation also fails outside a sparse set of endpoints for $\theta>2+\alpha-2\beta$.

**Boundary and next question.** The [anchored wheel](GILBREATH-ANCHORED-SIX.md) can have many separated turns but all its late turns lie in one small pair of residues modulo $Q$. The theorem excludes this geometry at polynomial $Q$ above the cutoff. [Five real local turns](GILBREATH-ANCHORED-SIX.md#five-free-turns-with-the-entire-earlier-local-wall-safe) show the failure of charging merely by number of turns. A power-scale scatter is still compatible with zero payment in the argument. Can the congruence $A(k-1,i)\equiv1\pmod3$ at the entrance $4\to3$ exclude the scattered configurations?

**FINITE-EXACT illustration.** Run `python3 -B gilbreath_phase_boxes.py` here. The [checker](gilbreath_phase_boxes.py) tests all dyadic $4\le B\le64$, $1\le D\le\min(8,B/4)$ dyadic, all date origins and offsets, and translated arguments in $[-2B,2B)$ on the fixed-borrow pieces. It checks 1,665,920 factorizations, 91,008 with wrapped order. For $B=4,8,16$, $D=B/4$, $n=3B+2$, it checks every nonempty subset of one circular date interval and both straight directions, 222,888 histories counting multiplicity.

## What changed across the two problems

The initial board was the same-winner bill, translated Sierpiński masks, the anchored wheel, exterior rank and the adjacent-product recurrence. The relevant [research card](../../../00-navigation/META-PATTERNS.md#keep-observer-recurrence-class-and-finite-head) is to keep the observer and finite head explicit.

* The prediction of distinct residues survives for **pairs**. The ignored coordinate in a date-only count is the right endpoint. A single borrow can change the entire high factor. [Aligned loss](GILBREATH-ALIGNED-LOSS.md) retains the borrow for a fixed record. The lower-endpoint expansion above retains it through a box of growing size. A fourth arbitrary mask remains open. The endpoint calculation uses its link to the last odd wall date.
* The pre-pull prediction of real consecutive free turns survives even under earlier local safety. The [five-turn example](GILBREATH-ANCHORED-SIX.md#five-free-turns-with-the-entire-earlier-local-wall-safe) and the incoming [primitive-divisor test](../../../research/hadamard-gilbreath-unpaid-wheel-primitive-divisor-test.md) concern different predicates. New prime factors can certify new arithmetic data while the smaller parent remains zero. The wheel model can keep the correct initial labels or the local example can keep consecutive primes. Neither keeps both through the whole path.
* For Rule 30 the useful deterministic statement is **forward** prediction. Matching future words do not by themselves specify the transient past. The [joint recurrence](RULE30-NIM-PLATEAU.md) retains the first missed bit and the [temporal filter](RULE30-NIM-FLANKS.md) retains the first boundary input. A flat observation of the center leaves room for growing complexity in the neighbors.

In both calculations the relevant operation is to carry the same witness through a change of scale. On the prime side the high quotient survives through its borrow and a payment is still an integer sibling. On the binary table side the same quadratic relation survives through its first discrepancy and every subsequent date costs one dimension. There is no corresponding rule charging every later prime turn after one positive payment.
