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


## Local saddle estimate: a square-root gain, and sharp formal entropy

The duration k and the exact odd count carry a local point-mass cost. Let u₀ be the positive tilt satisfying
```
R(t₀,u₀)=1,     u₀ R_u(t₀,u₀)/(t₀ R_t(t₀,u₀)) = α.
```
It lies numerically near u₀=0.72412823 and t₀=0.85998990. More intrinsically, the ratio on the left is the expected odd count per expected duration under first-return weights p_(j,o)=[z^j u^o]R ·t₀^j u₀^o. It is continuous and strictly increasing as a function of ln u at the positive root: its derivative is the variance of o−(mean ratio)j divided by the expected duration. The variance is positive since duration six occurs with both four and five hops. The ratios at u=1/2 and u=1 are respectively below 0.55 and above 0.70 (by substitution of the positive roots), so there is a unique tilt between them giving α.

Put η=−log₂t₀−α log₂u₀≈0.51142158. For at most D debt and |o−αk|≤C the correct upper bound for the number of admissible duration-k words is
```
O_(D,C)((1+k)^(D−1/2) · 2^(ηk)).
```
At D=0 and o the nearest integer to αk this is sharp in the **finite address language**. It need not be sharp for actual comparable-height returns on one fixed orbit.

Here are the pole details of the local bound (cf. [Flajolet and Sedgewick, Chapter IX](https://ac.cs.princeton.edu/home/)). The hub transfer series is 1/(1−R). A zero of 1−R on |z|=t₀, |u|=u₀ would force every term of R to have phase zero, by equality in the triangle inequality. The supports (6,4) and (6,5), recording duration and odd count, first force the phase of u to vanish. Then (4,3) and (9,4) force the phase of z to vanish. Thus the pole is jointly aperiodic. The portions avoiding the hub have only the subcritical loop factors already described.

Write T(v)=ln(t(e^v)). The positive pole extends analytically near v₀=ln u₀, and implicit differentiation gives T'(v₀)=−α and T''(v₀)=−σ², where σ²=E[(o−αj)²]/E[j]>0 under the return weights. Hence |t(u₀ exp(iψ))|≥t₀ exp(cψ²) for small ψ. The pole expansion there gives duration-k coefficients of size O(t₀^(−k) exp(−ckψ²)), plus an exponentially smaller remainder. Away from ψ=0 the joint aperiodicity and compactness give a uniform pole-free annulus beyond radius t₀. Fourier inversion in ψ now gives an O(k^(−1/2)t₀^(−k)) bound for an individual odd count after weighting by u₀^o. For the hub-to-hub series, the residue at ψ=0 is positive; when |o−αk| is bounded, scaling ψ by sqrt(k) gives a positive Gaussian integral and a matching asymptotic. These are actual finite CRT addresses, since the hub start determines the mod-45 mark and the named parity word fixes its dyadic class.

For positive debt, fix the lengths and identities of deleted hops as before. One remaining zero-debt block has length Ω_D(k). Apply the single-count bound to that block, after all other blocks' odd counts are named; sum those other counts using their original weighted total bounds. This gains k^(−1/2) in every placement, so the old k^D placement cost remains. Multiplying by the per-word seed progression bound gives the corresponding improvement for actual near-return counts.


## The logarithmic debt price is sharp for every fixed D in the formal language

At the mod-45 hub 9 there is a first return **9 → 8 → 36 → 9** with halving depths **2,1,3**. The first hop is unmarked and costs one debt unit; the other two cost none (the last is a 9 mark). This return has duration six, three odd sources and exactly one debt unit. Insert exactly D copies as separately marked first-return excursions among arbitrary zero-debt first returns. Because the marked excursions are exactly the ones containing debt, every resulting valuation word from the fixed hub has just one such decomposition. Its series is
```
(z^6 u^3)^D / (1−R(z,u))^(D+1).
```
At the same tilted root the pole now has order D+1. The residue coefficient in duration contributes a factor k^D with a positive leading constant, and Fourier inversion at the same Gaussian saddle still contributes k^−1/2. All nonzero angles remain exponentially smaller, by the same jointly aperiodic support. At o=nearest integer to αk the coefficient is therefore Θ_D(2^(ηk) k^(D−1/2)); the upper bound for all words of debt at most D was already proved above. Every word in the lower-bound family has a finite integer lift via the dyadic class and mod-45 head, but no lower bound on actual comparable-height visits of a single orbit follows. This shows the factor per unpaid halving cannot simply be removed from a word-count argument.
