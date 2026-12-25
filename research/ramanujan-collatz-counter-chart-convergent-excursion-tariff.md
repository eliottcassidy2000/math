# Chart recurrence forces quadratic macro time and superquadratic physical excursions

**PROVED (conditional on the existence of a faithful perpetual checkpoint compiler, not on Collatz).** Let (T) be the shortcut positive Collatz map. Suppose an infinite chronological sequence of distinct checkpoints (x_n=T^{t_n}(x_0)), (t_n<t_{n+1}), of a single orbit has a fixed finite chart bank: (x_n=P_{s(n)}(n)), where each (P_s) is a nonconstant polynomial or rational function, eventually growing positively. No bound on the intervening word lengths or restrictions on adaptive chart selection. Then for an unbounded sequence of integers (M),
$$
t_M\ge c M^2,qquad \max_{0\le j\le t_M}T^j(x_0)\ge c' M^{2/\theta}(\log M)^{\kappa/\theta}.
$$
Here the inherited Weil distinct-orbit exponent is (\theta=.965384441732\ldots, kappa=.356206565395\ldots), so (2/\theta=2.071713520\ldots). Moreover on these scales linearly many disjoint intervals between checkpoints of the *same* chart each have an intermediate site above the latter threshold (with a smaller constant). In particular a compiler with quadratic checkpoints cannot keep its whole physical path quadratically bounded. This does **not** exclude quadratic charts with superquadratic excursions.

## Inheritance and the extra mark

- [Checkpoint volume](https://github.com/eliottcassidy2000/each-problem/blob/0e138c200b34c9f71bda49d7b69c429729b92d8f/collatz/heraclitus-counter-compiler-height-volume-obstruction-20261225.md) already excludes affine charts with arbitrary macro lengths.
- [Bounded-menu identity DAG](https://github.com/eliottcassidy2000/each-problem/commit/7d28b449d5efb84e81ffd2b6c9e4781c039e9af9) excludes arbitrary polynomial/rational charts with bounded word lengths. The present proof discards individual word identity and retains repeated chart *names* and physical duration.
- [Actual odd-site height and reciprocal bound](https://github.com/eliottcassidy2000/math/blob/c0170b6412a48eaceeaeb315ee5fec1c5e0338c2/research/weil-principia-collatz-height-bound-optimized-log-gain.md): the total reciprocal contribution from odd sites above Y is (O(Y^{\theta-1}/(\log Y)^\kappa)). It follows from the exact r-step distinct-endpoint count, not random parity. Extending to all sites uses the geometric sum over odd parts as in the checkpoint-volume note.
- Old [branch toll and nonnumeric rank](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/collatz_branch_toll_rank_20261004.md) prices a longer physical branch even when rank and height disagree. The [root27 native machine audit](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/root27_machine_bridges_20261026/AUDIT.md) keeps transition and macro clocks separate. Here the missing sidecar is the native length and height of a repeated chart's return. Compare the [Plasma fixed-count continuation theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L1577-L1600): a prescribed suffix charges entropy for a fixed finite deadline, while the present result charges actual elapsed time without any independence assumption.

## Proof

Distinct checkpoints force the *entire* future trajectory to be injective (a repeat would give a periodic tail, hence finitely many distinct checkpoints). In particular the orbit tends to infinity. If the bank has S charts, partition the checkpoint indices in [ceil(M/2),M] into disjoint blocks of S+1. Within each choose two indices n<n+h of the same chart, h<=S. The resulting physical time intervals are disjoint, and their number N is at least c_S M for large M. Because only finitely many chart functions occur, and each has a positive leading term c_s n^{d_s} with d_s>0, for n in this range and h<=S,
$$
|\log_2(P_s(n+h)/P_s(n))|\le A/M
$$
with A fixed. Indeed the logarithmic derivative is (d_s/x+O(x^{-2})). More generally this direct bounded-lag ratio condition is the only chart regularity used.

Write L for the native shortcut length of one chosen interval and a for its odd inputs. The product identity gives
$$
\log_2(x_{n+h}/x_n)=a\log_2 3-L+e,qquad e=\sum_{\text{odd inputs }y}\log_2(1+1/(3y))\ge0.
$$
Weil's reciprocal estimate implies the total error over the entire injective orbit is finite: summing dyadic height bands yields a convergent geometric tail. Over intervals starting at time >=t_ceil(M/2) the sum of errors is therefore o(1). By disjointness, at most o(M) of the selected intervals have e>1/M. Thus at least c_S M/2 of them satisfy
$$
|a\alpha-L|\le (A+1)/M,quad \alpha=\log_2 3.
$$
No claim is made about their individual parity words.

Choose arbitrarily large reduced convergent denominators q of the irrational alpha, with numerator p and |alpha-p/q|<1/q², and take M=ceil(4(A+1)q). For 0<a<q/2, coprimality gives
$$
|a\alpha-L|\ge |ap/q-L|-a|\alpha-p/q|>1/(2q).
$$
This contradicts the preceding bound <=1/(4q). If a=0, L is a positive integer, also impossible. Hence each good interval has L>=a>=q/2, and since q is comparable to M, at least c_1 M disjoint intervals have length >=c_2 M. This proves the time bound. The same argument at arbitrary M gives a lower bound of order Mq where q is the largest convergent denominator <= M/[4(A+1)], but q need not be comparable to M at every scale.

## Physical height and many excursion intervals

Let (V(X)) count all distinct sites at most X on the hypothetical orbit. The inherited all-site estimate is (V(X)\le C X^\theta/(\log X)^\kappa). Use the length-L half-open time interval, so none of its L input sites belongs to another selected interval. There are at least c_1 M good intervals, each containing >=c_2 M distinct input sites. For
$$
X=c_3 M^{2/\theta}(\log M)^{\kappa/\theta},
$$
choose c_3>0 sufficiently small that V(X)<c_1 c_2 M²/2 for all large selected M. Then fewer than c_1 M/2 of the good intervals can have *all* their input sites <=X. Thus at least c_1 M/2 distinct intervals each reach a site >X. This proves the claimed many-excursion strengthening, not merely one high record.

If the charts have degree <=2, all their checkpoints through M are O(M²). The forced high sites are consequently strictly between the checkpoint endpoints at large M: a quadratic bank must repeatedly spend native time above its own encoding scale. The largest exponent under which the whole physical clock is excluded by this result is (2/\theta), with a log threshold (\kappa/\theta) at equality. This is an obstruction to a *bounded physical-height* chart compiler, not an orbit convergence theorem.

## Counterconditions and next tests

1. The same-chart condition cannot be replaced with two unrelated coefficient charts: their log ratio need not approach zero. Finite named chart recurrence is essential. Like the old marked tournament six-cycle seam, a coarse projection alone cannot identify the return being counted.
2. Counting intermediate repeats without injectivity would overcount volume, but faithful infinite distinct checkpoints rule repeats out in this deterministic map.
3. A proof excluding all quadratic checkpoint charts must bound excursions, or impose stronger constraints on their repeated parity-word return. A convergent-scale estimate cannot be silently promoted to all M; that needs quantitative control of successive denominator growth.
4. The recent integral Gram Fibonacci seam and fourth cumulant results illustrate the adjacent dictionary: individual coordinates may mix in a quotient, and exact return/cumulant constraints require named interactions. Here the invariant is the convergent-denominator obstruction to a small log multiplier, not a claim about Gram Smith factors or tournament moments.

No new literature-priority assertion, no computational verification used in place of proof. Numeric exponents are simply the displayed inherited constants divided by theta.


## Incoming improvement: critical translated-window entropy

The newly arrived [translated-window entropy proof](https://github.com/eliottcassidy2000/math/commit/9b36f9c652fc67b6f55b5334234255347a695872) gives the stronger volume bound V(X)=O(X^h/sqrt(1+log X)), h=H_2(log_3 2)=.94995552718..., by one-clock compression grouped by odd count. Its proof is compatible with the injective forward orbit here and does not require a new assumption. Replace theta,kappa in the height inversion above by h,1/2. Thus the **improved** threshold for linearly many disjoint excursions on the convergent scales is

$$
X=c M^{2/h}(\log M)^{1/(2h)},\quad 2/h=2.1053617172\ldots,\quad 1/(2h)=.5263404293\ldots.
$$

Additionally, *each* of the good same-chart return intervals (even if its location is high) has span at least c M^(1/h)(log M)^(1/(2h)), by applying the translated bound to its own L>=cM distinct sites. This is stronger than a running maximum assertion for that individual interval and independent of the chart intercept. The many-excursion claim is a pooled-volume statement, not an assertion that all intervals reach the common larger threshold. The two thresholds are different.

The critical entropy proof works by balancing the high odd-count binomial tail against the contracted low-count buckets, with the tuple of bucket identities retained. This supplies precisely the physical volume side of the present return-time proof.

## Next-denominator upgrade: a growing chart supplies the lower edge of the gap

The earlier argument bounded the absolute defect by A/M. A genuinely growing polynomial/rational chart has **two-sided** lag control: its log derivative is asymptotic to d_s/(x log 2), with d_s>0. Thus every selected same-chart return in [M/2,M] satisfies

$$
b/M\le \log_2(x_{n+h}/x_n)\le A/M
$$

for fixed b>0, A>0. Use the tail error cutoff b/(2M) instead of 1/M. All but o(M) of the disjoint returns obey

$$
b/(2M)\le a\alpha-L\le A/M.
$$

Let p/q be any convergent of alpha and Q its **next** convergent denominator. The sharp approximation inequality is |alpha-p/q|<1/(qQ). Take M=ceil(Cq) with C>4A fixed. Suppose a<Q/2. If q does not divide a, then |ap/q-L|>=1/q and a|alpha-p/q|<1/(2q), contradicting the upper defect A/M<1/(4q). Hence q divides a, and L=ap/q: the discrepancy from that integer is less than 1/(2q), whereas |a alpha-L|<1/(4q). Now

$$
b/(2M)\le |a\alpha-L| < a/(qQ),
$$

so a>bqQ/(2M). In either case a>=cQ on M=ceil(Cq). This is stronger than a lower bound by q, in particular at a large next continued-fraction digit. It does not assume that the digits of log₂3 are unbounded.

Consequently on these named convergent scales there are Ω(q) disjoint intervals each with Ω(Q) native odd steps (and at least as many total shortcut steps), hence total duration Ω(qQ). The translated critical entropy count improves the common excursion tariff to

$$
X=c(qQ)^{1/h}(\log(qQ))^{1/(2h)},\qquad h=H_2(\log_3 2).
$$

For any little-o cap of that size, all but o(q) of the good returns spend Ω(Q) input sites above it: truncate each interval to a fixed small multiple of Q steps and count the total low sites, which is o(qQ). This combines [the native occupation observation](https://github.com/eliottcassidy2000/each-problem/commit/06a37baf2273781936bf3b8dd9be864da0b8c00f) and the lower-edge refinement. Every good return has local span at least c Q^(1/h)(log Q)^(1/(2h)). If large next partial quotients occur, these improve on q² duration and q^(2/h) peak by the corresponding denominator ratio. Do not assert unbounded amplification as a theorem for log₂3.

More generally for M>=4Aq, up to any fixed constant times Q, the same proof gives a>=min(Q/2,bqQ/(2M)) and a total native-time lower bound Ω(qQ) for the selected block. No recurrence classification is used. The lower log-gap edge is the new essential mark: charts whose log derivative can vanish faster than 1/n need not supply it. For growing charts the positivity also excludes the short multiple of a convergent whose signed error is negative, but the absolute lower bound already proves the next-denominator tariff.

Historical transfer: [visible Berggren convergents without bounded-type assumptions](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/research/ramanujan_berggren_mask_visible_convergents_no_bounded_type.md) similarly retains the next denominator instead of homogenizing the rotation scale. That older Fourier result is distinct from the physical native occupation count. The remaining issue remains a superquadratic upper enclosure, not a claim that such excursions are impossible.
