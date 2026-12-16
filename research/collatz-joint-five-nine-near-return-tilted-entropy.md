# Near returns have lower entropy in the joint 5/9 low-debt automaton

The [joint mod-45 debt automaton](https://github.com/eliottcassidy2000/math/blob/3f200e50f010eee8149ee54a5ea21effef22a240/research/collatz-joint-five-nine-mark-halving-debt.md) counts all zero-debt shortcut words with exponent 0.52809598… per dyadic input bit. If the word is also a near return in *height*, one can improve the exponent to **0.511621** (or to about 0.511422 with the better fixed tilt given below). This is a count of near-return routes, not an occupancy bound for all starts in the band.

Precisely, fix D≥0. On one nonrepeating orbit on either signed shortcut rail consider odd starting heights and odd endpoints in the same interval [B,B+L] with B≥L≥2, separated by k shortcut steps comprising full odd-to-odd hops, with debt at most D. Their number of starts is
```
O_D((1 + L/2^k) · (1+k)^D · 2^(0.511621 k)).
```
In particular at k=floor(log₂ L) this gives O_D(L^0.511621 (log L)^D), uniformly in B, sign and orbit. A bounded set of neighboring lags permits the same order.

## The return forces a critical odd count

The exact [signed moving-table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) compares the table label ratio to 3^o/2^k. Between these two heights the physical table ratio stays in a universal bounded range (the endpoints differ by at most a factor two in height). The total signed logarithmic carry on any nonrepeating orbit is absolutely bounded uniformly in the starting value, by dyadic occupancy. Thus
```
|o − αk| ≤ C,       α=log₃2,
```
with a universal C even if the segment makes a deep excursion. Compare the stronger [signed return-lag budget](https://github.com/eliottcassidy2000/math/blob/3379d0002d863330b54187d3dcd61578ad0dc3b2/research/collatz-return-lag-deep-valley-budget.md), which controls the same difference for narrower height ratios and charges the actual excursion.

## Tilt the common automaton, not the two marks separately

Put an extra factor u on each odd hop of the known zero-debt graph (each hop contains exactly one odd source). Let z mark shortcut duration. The first-return power series at the state 9 is now
```
R(z,u) = z^15 u^5 + (z^4 u^3 + z^9 u^4)/[(1−z²u²)(1−z²u)].
```
The direct backbone 9→15→35→9 has three hops of total duration four. Taking 35→5 before the exit adds one hop of duration two, just like the optional loop at 5. The cycle 15→24→15 contributes two hops of duration two. Via 27→0, the other non-chain backbone has four hops totaling nine; the route through 24,15 adds the same optional two-hop factor as before. The remaining chain return has five hops of duration three. This also recovers the unweighted series at u=1.

Fix u=3/4. There is a unique positive solution t of R(t,u)=1 before either loop pole. It lies between 0.8410359 and 0.8410362 by direct substitution. The weighted count of finite zero-debt paths of duration k, weighting each by u^o, is O(t^(−k)): paths in the hub component have a prefix and suffix avoiding the hub and a renewal series 1/(1−R). Prefix/suffix poles have modulus greater than t; the other recurrent components have duration-one loop rate u and are also subcritical (ut<1). The pole at t is simple and unique on its circle, since the first-return durations include four and nine. Equivalently one can use the finite time-expanded positive transition matrix.

For at most D debt, delete the at most D charged hops, each of duration ≤D+3, and choose their positions. The zero-debt blocks pay O(t^(−m)) at their respective durations; the product of the deleted-hop weights and duration factors is bounded by a D-dependent constant. This gives O_D((1+k)^D t^(−k)) for the weighted count. Each path with |o−αk|≤C has weight at least a constant times u^(αk), so its unweighted count is O_D((1+k)^D(t u^α)^(−k)). The exponent −log₂t−α log₂u is 0.511620007… and hence less than 0.511621. For an optional sharper numerical value, taking the single fixed tilt u=0.72413 instead gives exponent approximately 0.511421582; the same positive-root method proves its bound, without assuming a saddle-point limit theorem.

Finally a named path fixes one input dyadic residue class (and also its head residue mod 45), so it contributes at most 1+L/2^k start heights in the interval. The proof does not guarantee a near return at the chosen lag and does not infer this smaller exponent for an orbit that keeps leaving its band.
