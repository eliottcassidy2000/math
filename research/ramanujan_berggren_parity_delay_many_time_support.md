# Many parity-delay reads: exact support test and a new limiting span

The [three-time support](https://github.com/eliottcassidy2000/math/blob/4477f1651772eaf0022bfa43ce97225979c57545/research/berggren-rank-one-parity-delay-three-time-support.md) has endpoint log 2. For N reads, there is an exact finite test with only 2(N−1) ordered mixed cases. Four reads already have a new algebraic endpoint: **log y₄, where y₄ is the root of y³−5y²+7=0 in (4/3,7/5)**. The outermost supported **total span** tends to log(9/4) as N grows, whereas the two- and three-time total spans are log 4. This uses the chart in the [rank-one overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fbbdfbc1beaf4ad625e128f04b675e0190702925/abstract-concepts/berggren-rank-one-parity-wait-overlap.md).

## Exact support test, with no continuous optimization in x

At fixed nonnegative lag h write y=e^h. In the per-genuine-parent logarithmic cutoff average of the product of N reports, different height shells overlap only finitely often and do not affect the limit. Each genuine parent supplies the one-window contribution. It is positive exactly for y^(N−1)<2. For mixed contributions use the small genuine slope 1<t<2, with normalized **physical** windows [t,t+1) and [5−2t,7−3t). These are the exponentials of the log intervals after removing the shared scale n. Their angular density is smooth and strictly positive.

If all N ordered reads can be covered by the union, they can be covered using just one switch: take a window containing the first point, use it through its last hit (it is an interval), then use the other. For either order [a,b),[c,d), and r first-window reads with 1≤r≤N−1, write z for the first positive physical cutoff. The strictly positive log-overlap requirement is
     
    max(a, c/y^r) < min(b/y^(r−1), d/y^(N−1)).
     
Equivalently the following four linear inequalities in t must have a common solution in (1,2):
     
    y^(r−1)a < b,   y^(N−1)a < d,   c < y b,   y^(N−1−r)c < d.
     
This is necessary and sufficient for strict positivity of the universal N-time average: a strict solution persists on an open angular interval. There is no appeal to pairwise correlations. For h<0 reflect the order of reads.

## Four-time endpoint

Let P be [t,t+1) and Q the other window. For y≥4/3, any pattern requiring at least two points in Q is impossible, since the maximum ratio of the Q endpoints is 4/3, reached only at t=1. Thus the only mixed candidates at those y are P,P,P,Q and Q,P,P,P. The latter would require y²t<t+1, hence t<9/7<4/3, but there Q starts after P ends. A single window cannot hold four points at these y.

For P,P,P,Q, the switch condition is t>(5−y)/(y+2), whereas the three points in P require t<1/(y²−1). Equality gives y³−5y²+7=0. The other nontrivial upper bound t<7/(y³+3) is slack at this collision, and the collision t is strictly inside (1,2). The first lower and upper bounds separate in the wrong order beyond the collision and cannot cross again on [y₄,√2); at larger y three points in P are already impossible. This proves the endpoint, approximately y₄=1.393098715, so the total four-time span is about 0.994591673.

## Large banks remember the contact of the windows

Let S_N be the supremal supported total span (N−1)h. The two windows touch at t=4/3, where they fill the physical interval [4/3,3) of log-length L=log(9/4). Nearby t>4/3 give overlapping windows with length arbitrarily close to L, so S_N≥L for all N≥2.

For an upper bound, any overlap chamber 4/3≤t≤7/4 has total physical endpoint ratio ≤9/4. In the separated left chamber, visiting both windows forces (5−2t)/(t+1)<y, so t>(5−y)/(y+2). Its complete endpoint ratio (7−3t)/t is then ≤(10y−1)/(5−y). In the separated right chamber the bridge forces t/(7−3t)<y, so t<7y/(1+3y). Its endpoint ratio is at most (10y+1)/(5+y), smaller than the preceding left-chamber bound for y≥1. A one-window ratio is ≤2. It follows that
     
    y^(N−1) ≤ (10y−1)/(5−y).
     
This bound is used only with y≤4, since the endpoint ratio of the entire union never exceeds four. Therefore h=O(1/N), and expanding at y=1 proves **S_N → log(9/4)**, with S_N−L ≤ (49/36)L/(N−1)+O(N⁻²). The exact test above retains the integer switch index, which this upper bound deliberately forgets. No claim is made about unaveraged cutoffs or cross-shell correlations with lags growing as the cutoff itself grows.
