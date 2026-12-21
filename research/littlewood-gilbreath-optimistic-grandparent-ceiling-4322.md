# The dense grandparent suffix ledger has optimistic width 4,322

Use the [last-reflection grandparent inequality](./littlewood-gilbreath-last-reflection-grandparent-suffix.md), record every integer cap, and grant each suffix an independently best possible Pascal baseline as in the [ordinary optimistic suffix analysis](./hadamard-gilbreath-optimistic-dense-suffix-ceiling-3057.md). This is a ceiling on that model, not an actual certificate on the prime tape. The new ceiling grows on a quadratic path that usually skips a column.

Let d=16, B=8192, j be the zero-based appended column, and S=B−h≥1 be its target surplus for cap h. Put T_j(S) for the dense optimistic finish time. The first appended column uses the ordinary old binary boundary, so T_0(S)=d+S. In the second appended column the grandparent is already binary from d; only the initial term and the possible last-tick reflection matter. Thus T_1(S)=max(d+g(1,S),T_0(S)+1)=d+2S. For j≥2 the recurrence is
```
T_j(S) = max( d+g(j,S), T_(j−1)(S)+1,
              max_(1≤q≤S)[ T_(j−2)(S−q+1)+1+g(j,q) ] ).
```
A grandparent cap h+q retires when the next lower cap is reached. The last reset on that plateau is one tick before that retirement, and the charge starts **two** ticks after the reset. That gives +1 in the grandparent term, not +2. Equal release times merely duplicate or are dominated by the higher retiring cap. The last-tick term guarantees permanence because the left predecessor is already at most h.

The [sharp stopwatch envelope](./littlewood-gilbreath-pascal-optimistic-half-rate-surplus.md) gives g(j,q)≤j+2q−1 and g(j,1)=j+1. Also g(2,q)=2q+(q mod 2) by the two-residue full code, so the j=2 maximum is d+2S+2+(S mod 2). For skew positions j≥1 define
```
A_(2k+1)=k²+4k       (k≥0),
A_(2k)=k²+3k−1       (k≥1).
```
For all S≥1, T_j(S)≤d+2S+A_j. The base cases are j=1,2; thereafter the grandparent term is bounded by d+2S+A_(j−2)+j+2, exactly d+2S+A_j. The last-tick predecessor term and the initial term are no larger, directly from these two quadratics. For odd S the displayed upper bound is **exact**, since j=1 and j=2 both attain it, and every later grandparent leg can take q=1, leaving S unchanged. Thus the extremizing path uses its high charge at the first position of the same parity, then takes startup-length grandparent jumps.

At h=1 the surplus 8191 is odd. Width m means j=m−1. The formula at m=4,322 gives **4,690,638**, and at m=4,323 gives **4,692,801**, just above the old deadline 4,692,519. So the optimistic width of this exact model is 4,322. This comparison is to the ordinary single-predecessor suffix ceiling 3,057, not a comparison of two attained prime-tape widths. One-hop grants, mixing the two ledgers, actual baseline compatibility, and retaining yet more time-row information are distinct models.