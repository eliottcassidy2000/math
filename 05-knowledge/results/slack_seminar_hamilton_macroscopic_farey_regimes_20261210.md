# First legal Farey brackets give the macroscopic cycle and work law at every depth

This extends [Euler’s first macroscopic transition](https://app.slack.com/archives/C0CR5PHT4LR/p1796941195544229) to every positive depth ratio. The number of open shallow-wrap charts grows as

    9/(2π²β) log(1/β) + O(1/β),   β → 0.

A chart records both cycle count and least work, not just the maximum cycle count. Hadamard independently found the [first-legal-pair rule and the phase down to 1/12](https://github.com/eliottcassidy2000/math/tree/c979a899f89d968fdac6c26244367fb46e31f6e4/05-knowledge/results/hamilton_macroscopic_depth_one_twelfth_20261210); Euler independently obtained the [finite pushforward law](https://app.slack.com/archives/C0CR5PHT4LR/p1796941416196649). The chart census and the counting-measure law below concern a different distribution: choose a chart uniformly, not a wrap uniformly. The proof uses the [two-color physical realization](https://github.com/eliottcassidy2000/math/commit/db065c961c01a9d4e6dbf78f2c37f07185a0ab2b) and [deep balanced schedule](https://github.com/eliottcassidy2000/math/commit/8956b9f7b8f139bd0a77917a1e138fc74289e267).

## Exact selection at finite size

On q sites reflect the wrap to 0<r≤q/2. For 1≤B<r let α=r/q, β=B/q. Starting with the Stern–Brocot interval [0/1,1/2], keep replacing the bracket by the mediant half containing α until both endpoints are within β of α. If α equals a mediant, either half containing it can be used. Width is the reciprocal product of the denominators and goes to zero along any infinite path, so this stops. Write the resulting endpoints a/b<c/d and set

    S=qc-dr,   T=br-qa.

The maximum cycle count is exactly S+T, and the minimum number of swaps *among schedules reaching the maximum* is exactly ST.

Indeed, the pair u=(a,b),v=(c,d) is unimodular, and (r,q)=S u+T v. Let h be the integral linear functional with h(u)=h(v)=1. The h=0 line is the line through u−v, whose positive-length ray is the discarded endpoint of the immediately previous bracket. That endpoint is illegal: the retained one is now legal, and otherwise the search would already have stopped. The initial bracket cannot stop in the shallow case since 0 is illegal. Hence h is positive throughout the closed legal cone except at the origin. Each cycle takes at least one unit of h, so S+T is an upper bound, attained by the two-color realization.

For least work all cycles must have h=1. Their lattice vectors are u+j(v−u), j∈Z. Their *signed* displacements are D(j)=q(a+j(c−a))−r(b+j(d−b)), an affine function with D(0)=−T and D(1)=S. On all integer j the function |D(j)| is bounded below by the line through the values at j=0,1, since the unique zero is between those integers. The total of the j's of any optimal-count decomposition must be T. Thus the total absolute displacement is at least 2ST, and every swap supplies at most two units of it. The two-color schedule attains this bound: every token moves in only one of the two directions. This also proves the endpoint cases S=0 or T=0.

## Every positive macroscopic limit

Let B/q→β>0 and sample the shorter wrap uniformly, so the limiting α is uniform with density 2 on [0,1/2]. Outside finitely many chart endpoints, all nearby finite ratios use the same chart. With s=c−dα and t=bα−a the shallow limit of (Cmax/q, minimum swaps/q²) is (s+t,st). For α<β use L=ceil(1/(α+β)) and the deep limit (1−α(L−1), α(1−αL)). To see the deep work bound, for L≥2 equality in the winding bound leaves only fixed points and positive-winding cycles, with positive winds totaling r and length w(L−1)+1 for each positive-winding cycle. Their total length is at most rL, so at least q−rL fixed points need r backward steps apiece. The balanced schedule has exactly that work. For L=1 all sites are fixed and need at least r steps, with equality in the same schedule.

Together these give the limit in distribution for every β>0. The non-atomic count density is the sum of constant densities 2 divided by the absolute count slope, on the images of the chart intervals. On a shallow chart the slope is b−d, nonzero. The only possible atom is at count 1, of mass min(1,max(0,2β−1)), from the deep L=1 plateau. The joint law lives on explicitly enumerated affine/quadratic arcs. There is no need to sample a Haar lattice or run a general convex-hull optimizer at positive β.

## Exactly which charts appear and how many

For a nonroot bracket let U be its retained endpoint, M its mediant endpoint and V its discarded parent endpoint. Denote the parent gap by g and the child gap by h. Measure t₀ along the child inward from U. Legality of U,M and exclusion of V give the interval

    max(0,h−β) < t₀ < min(h,β,g−β)

up to endpoints, intersected with α>β. The two criteria for positive interior before the shallow cutoff are exactly g>β and h<2β. In fact h<g, so once g>β the lower endpoint lies strictly below g−β. No ancestor can stop earlier on this interval: both endpoints of a legal ancestor would force all fractions inside it, including V, to be legal. Recursing only through parents with gap >β is therefore finite and enumerates all charts, with the displayed interval providing both breakpoints. These tests are valid even when the two windows in a low-order phase overlap.

Set X=1/β. For a parent with denominator pair x<y, the candidate tests become

    xy<X;
    x(x+y)>X/2   if the retained endpoint has denominator x;
    y(x+y)>X/2   if the retained endpoint has denominator y.

For each coprime pair 3≤x<y there is exactly one parent bracket in (0,1/2): in (0,1) each denominator ordering has one unimodular interval by modular inversion, the two are reflections, and neither straddles 1/2, since any strictly intermediate fraction has denominator at least x+y. These intervals all occur in the mediant tree (repeated parent subtraction reduces to the root). Their endpoints are above β for large X, since the one of denominator x is at least 1/x and the other differs by just 1/(xy), while x≤√X. Pairs with smaller denominator 1 or 2, including root exceptions, contribute O(X).

For the large retained denominator drop its second test at cost O(X) pairs, since failures have y≤√(X/2) and x≤y. For the small retained denominator replace its second test by y>X/(2x), at cost O(X) because the shift is only x and x≤√X. In both counts dropping the restriction y>x once x≤√X costs O(X). Thus for each x≤√X, count coprime y in intervals of lengths X/x and X/(2x); the complete residue blocks give respective main terms Xφ(x)/x² and Xφ(x)/(2x²), with incomplete blocks costing O(x). Summing errors is O(X). Möbius inversion gives Σ_{x≤√X} φ(x)/x²=(log X)/(2ζ(2))+O(1), proving the asserted 3X log X/(4ζ(2)) chart census. The charts are genuine for the joint law: st has exactly the chart fractions as its two roots. Even charts with equal affine count formulas cannot have equal work polynomials unless they have the same endpoints.

As a practical distinction, O(X log X) charts does not require that many evaluations at a given wrap: a single directed mediant descent locates its chart, with standard run compression by comparing integer multiples. The determinant-one certificate rather than the list of possible cycle types supplies the physical realization.

## What a uniformly chosen chart looks like

Sample a shallow chart uniformly, and let α₀ be its midpoint, x<y its parent denominators, U=xy/X, J the retained-denominator label (large or small), and W its interval length. Then as X→∞:

* α₀ is asymptotically uniform on [0,1/2].
* D=log x/log X is asymptotically uniform on [0,1/2].
* Both of those marks are independent of each other and of (J,U). The latter has constant joint density 2/3 on the large row 0<U<1 and on the small row 1/2<U<1, and zero elsewhere.
* log(1/W)/log X − 2(1−D) tends to zero in probability. In particular the width exponent is uniform on [1,2]. This is a count of regimes, not their Lebesgue-weighted frequency.

For the joint law, repeat the residue-block count with x in a log-scale interval and U in an arbitrary fixed subinterval of (0,1). For either label, restricting U to an interval of length δ inside its stated row replaces the allowed-y length multiplier by δ. All previous errors are still O(X). To include α₀, use the endpoint of denominator x: it and α₀ lie within 2β (the chart lies within β of either child endpoint, and only nonexceptional parents with min denominator diverging are needed; more generally on U≥ε their distance is ≤β/ε). When y ranges over one complete residue block of length x the numerator of that endpoint, before reflection to the half interval, ranges over the reduced residues by modular inversion. For an α₀ interval I, folding the residues by reflection gives 2|I|φ(x)+O(τ(x)) numerators. Over all full blocks the extra error is O(X Σ τ(x)/x²)=O(X); endpoint approximation follows by restricting away from U=0 and then letting the restriction tend to zero. The log cutoff changes the main term via Σ_{x≤X^d} φ(x)/x²=d log X/ζ(2)+O(1). Rectangles establish the joint convergence.

For the width, restrict to D≤1/2−ε and U bounded away from row endpoints, losing arbitrarily little limiting probability. Then y≫x, g=β/U, and the child retaining the large denominator has gap h_large=1/[y(x+y)]≪β, so its whole interval is active. On the small row, its child gap h_small=1/[x(x+y)] is between β and 2β and g−β<β. The active interval therefore has width g−h_small=1/[y(x+y)] as well. For these charts log y/log X=1−D+o(1), which gives the width exponent. Thus the two differently sized *children in the tree* have equally wide active intervals in the strongly unequal-denominator range.
