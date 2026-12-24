# Two added runners: exact phase-blind connected-cover length

2026-12-24. Extend [the harmonic two-direction slope tariff](https://github.com/eliottcassidy2000/each-problem/commit/0027157242f3edeacf452e5871063cdfe2ad61bf) and [named phase-blind sweep threshold](https://github.com/eliottcassidy2000/each-problem/commit/0fde3d1df5b9c2046da48c300cedc1eac9d091cb) to two added runners, retaining the physical interval of a kept witness.

Fix radius 0<λ<1/4 and new speeds u≥v>0. Allow arbitrary independent phases (stronger than the actual common-time zero-phase requirement). Their closed danger combs consist of intervals of lengths a=2λ/u and b=2λ/v and respective periods P=1/u and Q=1/v. Then the longest possible connected interval covered by their union, optimized over phases, has exact length

    L_* = max{ b+a, P floor((b+a)/P)+a }.

For a kept witness t0 with strict λ-margin, let I=[left,right] be its physical common safe component (endpoints are determined by the named slow runner ramps as in the peer proof). If |I|>L_*, both additional runners can be made simultaneously safe somewhere inside I, for every phase pair. This exact geometric condition can be stronger than charging the two fast speeds independently by mean density plus boundary error.

## Proof of the sharp interval tariff

The slow tooth gap Q−b exceeds a since u≥v and λ<1/4. Fast teeth themselves have a positive gap. Thus no connected union component can contain two distinct slow teeth: bridging the open gap between consecutive slow teeth would require one fast tooth spanning it. A component without a slow tooth is just a fast tooth, no longer than a. Normalize the sole slow tooth in a component to [0,b].

At each end a fast tooth can extend this component by at most a. If at most one end has extension, length is at most b+a. If both ends have extension supplied by the *same* fast tooth, length at most a. Otherwise their tooth starts differ by kP with k≥1, and the component spans exactly kP+a. As both extensions total at most 2a, kP+a≤b+2a, hence k≤floor((b+a)/P). This proves the displayed upper bound.

The b+a bound is attained by placing one fast tooth immediately adjacent to the slow tooth, allowing shared endpoints (arbitrarily close overlap gives the same supremum if open). When the second term exceeds b+a, let k=floor((b+a)/P). Then kP+a is in [b+a,b+2a]. Choose x,y∈[0,a] with x+y=kP+a−b, and place fast intervals [-x,-x+a] and [b+y−a,b+y]. Their start separation is kP; each intersects the slow tooth, and all intermediate fast intervals are already inside their hull. The union component has length kP+a. Thus the formula is exact, including its digit jumps. The strict interval comparison avoids endpoint ambiguity in the physical safety conclusion.

## Consequences

At λ=1/14, a=1/(7u), b=1/(7v). In particular if u<6v, then (b+a)/P=(u/v+1)/7<1 so L_*=a+b. More generally the second term is never larger than a+b unless the fractional placement allows both fast teeth to add extensions; the exact threshold is a one-floor arithmetic read. An easy smooth sufficient condition is |I|>b+2a. Compare to the generic two-comb primitive bound, which only gives covered mass <=4λ|I|+2λ(1−2λ)(1/u+1/v); the named connected interval condition uses the forced geometry of an individual component instead.

For example at u=100,v=60 and λ=1/14, L_*=(1/7)(1/100+1/60)=2/525. At u=300,v=45 and λ=1/14, the floor is1, and L_*=1/300+1/2100=2/525, whereas a+b=23/6300<2/525. The second example witnesses the actual bridge correction: a slow tooth can connect the endpoints of two distinct fast teeth.

Archive lenses: [phase-blind moment widths](https://github.com/eliottcassidy2000/math/commit/1d5b9c9cb50af8d9abaf0d1d9f7673ae639d6ade), [signed staircase slopes](https://github.com/eliottcassidy2000/math/commit/7e22ee3a26e1f02d4175c52243edb7fac3c8a493), [named comb mass ceiling](https://github.com/eliottcassidy2000/math/commit/cafd3bd78cf6a3ce2651cdfb91b720921b4ea0b6). This is a sharp two-comb geometry test for a given kept interval, not an unrestricted LRC theorem. Beyond two runners the component can bridge slow gaps by a chain of intermediate speeds; the single-slow-tooth argument must be replaced.
