# Two overlapping comparison degrees: constant geometry, linear site sweep

The [weighted isolated-channel formula](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md) splits by degree only if no selected remainder pays two bills. [Hardy's fractional cover](https://github.com/eliottcassidy2000/math/blob/0bcdbd6aa2253b18f4d628c03b38608647ab3634/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md) handles overlap, and [Nemenyi's low-site reduction](https://github.com/eliottcassidy2000/math/blob/1d94d8695d8ad904fdc423e6360674b00b71e557/research/erdos-higher-full-overlap-lp-degree-sequence-compression.md) retains one low-site position and value per degree. The [concurrent two-degree arrangement](https://github.com/eliottcassidy2000/math/blob/41084f8073d4aa261595c52dbd39f0ca3cda777d/research/erdos-935-overlapping-channel-interior-load-and-finite-arrangement.md) independently eliminates continuous optimization. Here the arrangement is independent of the chosen low sites, which also eliminates the quadratic position search. A constant-size planar arrangement plus a linear sweep over the marked sites suffices. The same rule accepts unequal positive right-hand sides, so it can retain the log-log terms too.

## Model and finite arrangement
Divide each degree's pair constraint by its own right-hand side L_d>0. At a site a producer (a,b,c) buys gains (a,b) at cost c>0 per unit, where a and b are the two normalized tame coefficients. A site's price Phi(x,y) is the minimum cost of meeting both thresholds x and y, possibly with oversupply. Keep the cheapest producer of each direction after normalizing scale. For two odd prime degrees there are only two axis directions and one shared positive slope; for an odd prime and degree four, there can be two shared slopes because the quartic gain is 2 or 3 before normalization.

A single site's price is linear on each cone of the nonnegative quadrant bounded by axes and the rays of all allowed producers. One way to see this is in the dual: maximize xu+yv subject to u,v≥0 and au+bv≤c for each producer. The active vertex changes only when the demand crosses an edge's outward normal, hence one of the producer rays or an axis. A missing coordinate makes the price infinite away from the appropriate axis; on that axis it is linear. This argument is only about a finite rational LP, including when two directions cost the same.

In each channel, replace a feasible gain vector by one low value t∈[0,1/2] at a chosen anchor and 1−t elsewhere. If all gains were at least one-half, use t=1/2; otherwise use the minimum and the pair inequalities for every other site. This replacement means *lowering demanded thresholds*, not physically removing excess gain from a shared producer. It cannot raise cost. Thus consider two independent low values t,u, and one low site for each.

Draw the four box boundaries and, for each shared slope b/a, all four lines
```
y = (b/a)x,    x ∈ {t,1−t},  y ∈ {u,1−u}.
```
The result is independent of the two anchor choices. On each face every site's price for every anchor placement is linear (or structurally infeasible off an axis), so the global minimum is attained at a vertex. There are at most 66 pairwise boundary intersections to test in the odd-prime-plus-quartic case, and at most 28 with two odd primes. Coincident, parallel and out-of-box pairs can simply be skipped.

## Linear placement for each vertex
Compute the four possible prices per site for low/high choices. The all-high baseline changes at only the two anchor indices. If the baseline is finite, coincident anchors need one low/low correction, and distinct anchors minimize Δ₁(i)+Δ₂(j), i≠j. Track the two smallest labeled differences in each role. If baseline is infinite at exactly one site, at least one anchor must be there; one scan handles both roles and coincidence. If two sites are infinite, try both assignments. More than two infinite baseline sites means infeasibility. Each arrangement vertex costs O(k) arithmetic operations for k sites after producer compression, no sort and no optimization over all k² ordered site pairs.

## A genuine noncorner test
At threshold r=24 use two sites with menus {4,12} and {3,19}, and right-hand sides both 1. Remainder 12 is invisible. Let A multiply remainder 4 at the first site, B multiply remainder 19 at the second, and C multiply remainder 3 at the second. The constraints and cost are
```
2A+2B≥1,  3B+3C≥1,
cost = 28A+43B+27C.
```
For B between 0 and 1/3 the minimum conditional cost is 23−12B; between 1/3 and 1/2 it is 14+15B; beyond that it is 43B. The unique optimum A=1/6, B=1/3, C=0 costs 19. Testing only the all-halves or single-zero endpoints (t,u∈{0,1/2}) costs at least 20: the least such case uses A=B=1/4 and C=1/12. Thus the shared-ray intersections cannot be discarded even if one is only after the first logarithmic exponent. This generalizes the retained breakpoint in [Gauss's two-odd-prime example](https://github.com/eliottcassidy2000/math/blob/86309735e15b8d9d8c90677bb7223b09fa7b557a/research/gauss-erdos-odd-overlap-uneven-two-prime-channel-threshold.md).

This proves the exact value of the comparison LP, not simultaneous realization of these producer purchases by integer starts and not an upper bound for the original #935 question.
