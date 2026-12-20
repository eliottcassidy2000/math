# Exact finite deficit banks have at most one exceptional interior lane

Let c be the unique inflection point of Δ from [the continuum proof](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md). For any finite Q,D, a maximizer exists by compactness. If 0<D<Q, no lane at 1 can coexist with a lane in (0,1): moving a small amount to the latter increases gain because Δ'(1)=0 and Δ'>0 in (0,1). Configurations containing only zeros and ones are retained as explicit candidates.

Among interior positive lanes, the common stationarity derivative can have at most two solutions, one below c, one above c. If two lanes lie below c, perturbing them antisymmetrically gives positive second variation, an impossibility. Thus there is at most one smaller exceptional interior lane, with all larger interior lanes equal. This yields an exact finite one-dimensional optimization over each active count:
    
    max over k=1,…,Q−1 and x∈[0,min(c,D)] :
         Δ(x)+k Δ((D−x)/k),

where terms are included only if the stated lane count fits, the other positive lane is in [c,1], and endpoints and homogeneous candidates are included separately. The exceptional lane may be absent. This reduces the original Q-dimensional problem to scalar comparisons for all Q,D; removing the exceptional candidate in every finite bank needs a separate proof.

## Bounded total deficits stabilize at a finite bank size

The reduction addresses the complementary range to the diverging-total rounding law. An optimizer uses at most ⌊D/c⌋+1 positive lanes: in a nonhomogeneous interior candidate every positive lane except the one exception has deficit at least c, and in a homogeneous optimizer with more than one positive lane its common deficit must be at least c by the same second-variation test. The endpoint-only case uses D whole lanes. Thus, for fixed D, once Q≥⌊D/c⌋+1 the optimal **total** gain is independent of Q; new lanes only add zero deficits. For 0<D≤c the single active lane is uniquely optimal up to placement, since strict convexity of Δ on [0,c] and Δ(0)=0 make merging any two positive deficits increase the gain. This gives an exact small-total boundary without any numerical approximation to c.
