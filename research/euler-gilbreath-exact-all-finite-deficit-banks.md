# Exact finite deficit banks have at most one exceptional interior lane

Let c be the unique inflection point of Δ from [the continuum proof](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md). For any finite Q,D, a maximizer exists by compactness. If 0<D<Q, no lane at 1 can coexist with a lane in (0,1): moving a small amount to the latter increases gain because Δ'(1)=0 and Δ'>0 in (0,1). Configurations containing only zeros and ones are retained as explicit candidates.

Among interior positive lanes, the common stationarity derivative can have at most two solutions, one below c, one above c. If two lanes lie below c, perturbing them antisymmetrically gives positive second variation, an impossibility. Thus there is at most one smaller exceptional interior lane, with all larger interior lanes equal. This yields an exact finite one-dimensional optimization over each active count:
    
    max over k=1,…,Q−1 and x∈[0,min(c,D)] :
         Δ(x)+k Δ((D−x)/k),

where terms are included only if the stated lane count fits, the other positive lane is in [c,1], and endpoints and homogeneous candidates are included separately. The exceptional lane may be absent. This reduces the original Q-dimensional problem to scalar comparisons for all Q,D; removing the exceptional candidate in every finite bank needs a separate proof.
