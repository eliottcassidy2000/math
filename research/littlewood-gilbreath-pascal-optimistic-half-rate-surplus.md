# The unavoidable Pascal startup is followed by at most twice the optimal charge

For j free Pascal columns, write r(j,L) for the binary covering radius on L observations, and g(j,q) for the earliest L at which that radius can pay q>0 odd charges with the best possible baseline. The [exact all-period recurrence](./hardy-gilbreath-pascal-all-periods-height-pipeline-ceilings.md) gives the sharp uniform bounds
```
ceil(s/2) ≤ r(j,j+s) ≤ s,       j≥0, s≥0;
j+q ≤ g(j,q) ≤ j+2q−1.
```
These are optimistic calibration bounds, not bounds on the actual stopped window from the prime tape. Both envelopes are attained for every s and q: j=0 gives the larger radius, j=1 the smaller. At j=1 the binary code consists of the two constant words.

Here is also a compact recursion for the *surplus* Δ(j,s)=2r(j,j+s)−s above the half-rate. Set Δ(0,s)=s. For j>0, put R=2^ceil(log₂j), h=R/2, and j+s=kR+d with 0≤d<R. Define
```
B=floor(k/2)R+(k mod 2)d,
D=2B−s = j−d if k is even, and j+d−R if k is odd.
```
If D≥0, then Δ(j,s)=D. Otherwise Δ(j,s)=Δ(j−h,−D), with j−h an integer because the negative branch cannot occur at j=R. This reduces the free-column count at every step.

Indeed, if k is even and d≤j, the residual window in the covering-radius recurrence has length max(0,d−h)≤j−h. If k is odd and d≥R−j, its length max(0,h−d) is again ≤j−h. In both cases the residual covering radius is zero, so Δ=D. In the opposite branches its length is exactly (j−h)+(−D), and subtracting the old s leaves exactly the surplus of this smaller problem. The full-power case j=R has D≥0 and needs no recursion. This proves Δ≥0. The upper bound r≤s is systematic syndrome solving: the first j report coordinates are free, so every particular syndrome can be produced by a correction supported in the last s coordinates (the time-difference operator has diagonal coefficient 1 on those unknowns). See the [state-free restart](./littlewood-gilbreath-pascal-charging-window-state-free-restart.md) and [short register](./gauss-gilbreath-local-charge-low-bit-catalog.md). At s=0 the charge is zero; at s=1 it is exactly the local syndrome bit, not uniformly one on the real source.

One practical consequence: a search for the best possible local stopwatch only needs to bisect in [j+q,j+2q−1], not a generic interval proportional to j. Determining the actual stopwatch still requires the anchored source bits.