# Exact finite digit criterion for a bank of Fermat-factor volume clocks

Use the [sharp all-lags law](berggren-fermat-factor-two-volume-all-lags.md) on the stable phase chart for an odd Fermat factor p≥5. Let e be its exponent in the Fermat number; normalized volume W(t) is a unit and has two phase sheets distinguished by u=(t−1)/p^e versus −u modulo p. Let reads report W at known rung offsets ℓ_i to moduli p^(K_i), where every K_i is finite. Set
```
d(i,j) = e + v_p(2^|ℓ_i−ℓ_j|−1) + v_p(5) + 1
```
for distinct offsets. There is a worst-case exact decoder of the lost sheet iff some pair satisfies
```
min(K_i,K_j) ≥ d(i,j).
```
In particular no number of strictly subthreshold readings can pool into a missing digit. Both readouts need the threshold, not just the later one. This is a deterministic precision statement without reporting errors.

For sufficiency use the earlier volume at precision d(i,j) to form the residual W(later)−2^(2|ℓ_i−ℓ_j|)W(earlier) to that same precision. The first informative residual digit in the all-lags law determines the sign of u, since its coefficient is a known nonzero multiple of u modulo p. The phase sign translates to any other fixed rung by multiplication by a known unit on u modulo p.

For necessity choose one read a of maximum precision and choose two phase lifts with exactly equal W at a, one on each sheet (both exist in the stable Fermat phase closure). For any j overlapping a's offset the readings are already equal. Otherwise their first possible disagreement at j is precisely digit d(a,j). For a later j this is the all-lags result. For an earlier j, write r=2^(ℓ_j−ℓ_a), now a rational p-adic unit, and use t↦t^r, the inverse of repeated squaring on 1+p^e Z_p. The same binomial proof of the lag law holds for this r: its integral p-adic exponent is a limit of nonnegative integer exponents, and the congruence and normalized first digit extend by continuity, choosing approximants preserving v_p(r−1). Since v_p(r−1)=v_p(2^|ℓ_j−ℓ_a|−1), the threshold is symmetric. Without a qualifying pair, K_j<d(a,j) by maximality of K_a, so the opposite sheets give identical reports everywhere. Their finite prefixes are also realized on the actual orbit, since that orbit is dense in its stable phase closure.

For example, at 641 consecutive offsets require two normalized digits on *each* return. Offsets separated by 64 need three on each. Ten reads at offsets 0,64,…,576, each at only two digits, cannot distinguish the sheet; one second-digit read one rung later alongside any two-digit read from that bank repairs it. This does not address rational orientation, only recovery of the local phase.
