# Exact lonely-time measure in polynomial bit time for fixed speed count

**Status: PROVED algorithmic reduction**, using [Barvinok's fixed-dimensional lattice-point theorem](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Barvinok/barvinokpolytime.pdf). No run-time claim uniform in the number of runners, no implementation benchmark, and no LRC lower bound.

The [speed-adapted endpoint clock](riemann_lrc14_endpoint_length_factorization_20261210.md) counts components through modular row filters. Its coprime and [separator](riemann_lrc14_endpoint_separator_intervals_20261210.md) shortcuts are useful, but even a connected row graph can be counted exactly without scanning an orbit of length v. One integer variable per speed unwraps its phase, and one further variable converts the interval measure to unweighted lattice counting.

## The anchor polytope

Fix an ordered list of n positive integer speeds and one anchor v. For the threshold 1/14, put t=(14j+1)/(14v), with 0<=j<v integer. Introduce an integer k_w for each speed w other than the anchor and set
`X_w = w(14j+1)-14v k_w.`
For the anchor simply take X_v=v. Impose v<=X_w<=13v. For each speed earlier than v also impose X_w>=v+1. The basic inequalities force k_w to be the unique integer part of w t, and the extra inequality makes v the first positive contact. Consequently lattice points are in bijection with starts owned by v, including point components. There are n integer variables, and the polytope is bounded: j is bounded and each k_w is in an interval of bounded width determined by j.

The remaining length of the component at that start is min_w (13v-X_w)/(14v w). For a rational cutoff ell, imposing (13v-X_w)/(14v w)>=ell for every w gives the exact count of starts at least that long. To count only positive-length intervals, instead impose X_w<=13v-1 on all rows. The difference from the base count gives the number of isolated points. Summing the anchor counts has no duplicates by the ownership convention.

## One lift gives the exact measure

Let H=lcm of the speeds. Add one integer z and impose
`1 <= z <= (H/w)(13v-X_w)`
for every speed w, also including the anchor. At a fixed base point there are exactly 14 v H * L(t) possible z, where L(t) is the length of that component: the simultaneous upper bounds already take the correct minimum, with no need to identify the ending owner. Point components yield zero lattice points in the lift. Divide the lifted count by 14 v H and sum over anchors to obtain the exact total good measure. The computation has n+1 integer variables per anchor, so dimension stays fixed. All rational and integer inputs have polynomial bit length in the speeds and the supplied cutoff, including H (its bit length is at most the sum of the speed bit lengths).

Barvinok's theorem therefore gives polynomial bit time for the exact component counts, length-cutoff counts, and good measure at fixed n. Existence of a threshold time is the nonzero base-count test, not nonzero measure, since isolated good times are possible. This generalizes verbatim to any rational threshold a/b strictly between 0 and 1/2: use t=(bj+a)/(bv), lower and upper numerators av and (b-a)v, and the measure denominator bvH.

**Control.** With speeds 1 and 2 and threshold 1/14, the two components are [1/14,13/28] and [15/28,13/14]. In speed order their owners are 1 and 2. Both lengths are 11/28, so the respective lifted counts are 11 and 22, and the exact measure after scaling is 11/14. The [factored example with thirteen speeds](riemann_lrc14_endpoint_length_factorization_20261210.md) illustrates why a short count representation matters: listing the individual intervals can be far more expensive than calculating their number or total measure.
