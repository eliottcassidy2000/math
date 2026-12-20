# Fixed-round adaptive quintic reads turn log into iterated log

The [quintic one-probe budget](https://github.com/eliottcassidy2000/math/commit/f87fc1df4339b6b6f298ff5e177be8f80e045b1e) costs asymptotically \(12p^2(\log p)^2/\pi^2\) named generators. In the same exact-probability model, allow \(t\) adaptive queries, for a fixed \(t\), and charge the **sum** of the generator counts on the most expensive answer path. The optimal cost is
\[
 G_t(p)\sim \frac{12}{\pi^2}\,p^2(\log^{(t)}p)^2,
\]
where \(\log^{(t)}\) means iterated natural logarithm, not a power. If the \(t\) probes must instead be fixed before seeing any answers, the cost is asymptotic to \(12p^2(\log p)^2/(t\pi^2)\). Thus a second adaptive round changes the order, while a second nonadaptive round only changes the leading constant. This is about exact probes and their generator cost, not the sample complexity of estimating probabilities.

## Ordinary partition tree

Use the existing code realization: one partition label \(\lambda\) assigned to an ordinary candidate costs \(10|\lambda|\) generators in a query, can be assigned to many candidates in that query at the sum of those separate costs, and can be reused across queries. The query returns the label of the true candidate. The empty label costs zero. The finite number of irreducibles per palette type never binds the constructions below, which use only \(O((\log p)^2)\) weight per candidate per query. Conversely the Pfaffian lower bound charges at least this total partition cost for a query. The [adaptive quartic discussion](https://github.com/eliottcassidy2000/math/commit/b014f00032bcf6e06dd892a2d8b87ff522f40694) uses the same tree of response groups but a per-call cap, not the sum-along-path objective here.

Let \(F_t(s)\) denote worst-path cost in units of partition weight for \(s\) ordinary candidates. Let \(w_i\) be the partition weights in increasing order, starting with the empty partition. The exact recurrence is
\[
 F_t(s)=\min_{\substack{n_1\ge\cdots\ge n_g>0\\\sum_i n_i=s}}
 \left(\sum_i n_i w_i+\max_i F_{t-1}(n_i)\right),
\]
with \(F_0(1)=0\), \(F_0(s)=+\infty\) for \(s>1\). The root costs the sum over candidates of their assigned response weights. For fixed group sizes, assigning the cheapest labels to the largest groups is optimal by the rearrangement inequality. Each child can be solved independently. In particular \(F_1(s)=W_s=\sum_{i\le s}w_i\sim s(\log s)^2/c^2\), \(c=\pi\sqrt{2/3}\), by [Hardy–Ramanujan](https://doi.org/10.1112/plms/s2-17.1.75).

For every fixed \(t\ge2\),
\[
 F_t(s)\sim (4/c^2)s(\log^{(t)}s)^2.
\]
For the upper bound split nearly evenly into \(g=\lceil(\log^{(t-1)}s)^2\rceil\) groups. The first cost is no more than \(s w_g\sim (4/c^2)s(\log^{(t)}s)^2\). The worst child costs only \(O(s)\) by the inductive bound at size \(\lceil s/g\rceil\). This proves the upper order and leading constant.

For the lower bound take an optimal tree whose cost is at most the upper bound. Let \(m\) be its largest first group. If \(m<\sqrt{s}\) then \(s/m>\sqrt{s}\). Otherwise \(F_{t-1}(m)\gg m(\log^{(t-1)}s)^2\) by induction and comparison of iterated logarithms at \(m\ge\sqrt{s}\). It follows in both cases that
\[
 s/m \gg (\log^{(t-1)}s)^2/(\log^{(t)}s)^2.
\]
At the first query every response label has multiplicity \(\le m\); filling the cheapest labels to capacity gives a cost at least \(mW_{\lfloor s/m\rfloor}\), hence \(\ge(1-o(1))s(\log(s/m))^2/c^2\). Since \(\log(s/m)\ge (2-o(1))\log^{(t)}s\), the bound matches. This proof also shows why allowing balance of equal-sized groups suffices at leading order, without asserting exact finite balance.

For nonadaptive \(t\) queries every candidate has one ordered \(t\)-tuple of partitions; the total paid cost is the sum of their total tuple weights over candidates. The number of tuples of weight at most \(w\) has log asymptotic \(c\sqrt{tw}\). The lower bound takes every coordinate from weights \(\le\lfloor w/t\rfloor\); the upper sums over at most \((w+1)^t\) allocations and uses \(\sum_i\sqrt{w_i}\le\sqrt{tw}\) for those coordinate weights. Thus the sum of the cheapest \(s\) distinct tuple weights is asymptotic to \(s(\log s)^2/(t c^2)\).

## Exceptional codes and quintic normalization

The actual field has at most two exceptional candidates. A lower bound follows by restricting to ordinary candidates. For upper bounds, dispatch exceptional candidates at the first query using two designated nonempty codes (physical partitions \((1)\) and \((2)\), whose reports repeat each part five times), reserving these two labels from the ordinary pool. This adds constant physical weight; removing two fixed labels does not alter any leading cheapest-label estimate. Exceptional outcomes identify their candidates immediately, and ordinary outcomes follow the ordinary tree. The same strategy separates them nonadaptively by reserving two first-coordinate labels. With \(s\sim p^2/5\), for \(t=1\) one uses \(\log s\sim2\log p\); for \(t\ge2\), \(\log^{(t)}s\sim\log^{(t)}p\). Multiplying by ten gives the stated unified constant.

A separate unrestricted-round check: for ordinary types the exact worst-path partition budget is \(s-1\). At a query with \(s'\) live types, the cost is at least \(s'-m'\) where \(m'\) is its largest response-group size (at most \(m'\) types can have the zero label). Follow a largest branch and telescope. Balanced binary splits using empty or \((1)\) attain this cost with at most \(\lceil\log_2 s\rceil\) queries because at each such split the positive branch can be the smaller side. The bounded-\(t\) asymptotic is not uniform at \(t\) growing with \(p\).

## Atlas transfers

- [The physical-access versus reply-history distinction](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) motivates charging the actual named generators along a branch instead of counting a reply as a unit-cost probe.
- [Mandatory coverage at equality](https://github.com/eliottcassidy2000/math/commit/a002004e161acf040918b01521e92b00f5f93efb) keeps total weight distinct from slots. Here maximum branch size is precisely the capacity of one response label.
- [Parity-bank rigidity](https://github.com/eliottcassidy2000/math/commit/f2ef5997bb33fd81365d10e375e045bc7c1d8634) keeps different phases of a label budget separate. Treating the adaptive object as a flat tuple would miss the iterated-log saving.
