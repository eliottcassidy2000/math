# Dense coherent triangular models have sharp overhead 4·2^(1/3)

This continues [Cauchy's coherent balanced clock](https://github.com/eliottcassidy2000/math/blob/4d4d4855c4dd2ad387ab82defed91b48e69a04e9/research/cauchy-triangular-halting-clock-coherence-forces-balanced-diagonal.md). Sampling at successive doublings can retain optimal leading coefficient, but sampling through horizons with ratio tending to one cannot. If finite two-mark models Q_i agree to depths L_i→∞, L_{i+1}/L_i→1, and Q_{i+1}→Q_i preserves both marks, then
```
limsup |Q_i| / ((9/2)L_i³) ≥ 4·2^(1/3) = 5.039684…
```
This is the **infimum over chains**, approached by staggered dyadic clocks, even when models are required at every integer depth. Attainment by one chain at the exact constant is not claimed.

## Two jumps have to use the same budget

By the [depth-twelve presentation and split model classification](https://github.com/eliottcassidy2000/math/blob/dbb1370c7c0b848d146b2c6cb59df427cde6c846/research/euclid-triangular-clock-parity-law-from-depth-twelve.md), eventually the order is 6mN, where the dihedral period m divides its successor and Eisenstein kernel ideal I contains its successor. Here N=[ℤ[ζ]:I]. A strict period change multiplies m by an integer at least 2. A strict ideal change multiplies N by the norm of a nonunit, at least 3. The pure word bounds give m≥L−5 and N≥(3/4)(L−6)². Both rails grow unboundedly.

For a contradiction, suppose the normalized order is eventually bounded by C<4·2^(1/3). A simultaneous jump buys a factor at least 6 at a depth ratio tending to one, impossible. At an ideal jump let t be the new depth, m the current unchanged period, x=m/t, and N_old the index before the jump. The previous depth is asymptotic to t, so N_old≥(3/4)t²(1−o(1)). An ideal jump by factor B therefore costs at least Bx−o(1) of the pointwise cubic leading budget. At the next period jump, the new depth is at most (m+5)(1+o(1)): the immediately preceding model still has period m. The order there costs at least 2B/x²−o(1) in the same normalization, because the enlarged ideal index persists. The error terms are uniform along the tail: x stays bounded above and bounded away from zero by the order bound and pure word bounds.

If infinitely many ideal jumps have B≥4, minimizing max(4x,8/x²) gives exactly 4·2^(1/3), a contradiction. Thus every sufficiently late ideal jump has B=3.

There cannot be two ideal jumps between successive period jumps infinitely often. If there are, start the budget at the first of them. The first costs at least 3x−o(1); by the next period jump the ideal index increased at least ninefold, so it costs at least 18/x²−o(1). Even their optimal balance is 162^(1/3)>4·2^(1/3). Therefore there is at most one ideal jump per period interval eventually. After j late ideal jumps we have N=N₀·3^j but m≥c·2^j. The pure bounds and a bounded normalized order instead imply m≈L and N≈L² with bounded comparison factors, hence m≤C′√N. Since 2>√3, this is impossible. This second obstruction uses long-run growth, not a repeat of the one-jump estimate.

## Sharp staggered construction

Take balanced ideals with even hexagonal minima h_j=2^j h₀ and indices 3h_j²/4. Take periods m_j=2^j m₀ with rational phase r=m₀/h₀ in (1,2). At each integer depth L choose the least h_j>L and the least m_j>L independently. Both translations are protected outright, so these are valid models, and they are nested on the two marked generators. As L rises through the two thresholds h_j and m_j in a band, the order jumps alternately by 4 and 2. The two normalized peaks are exactly 4r and 8/r² (up to any finite initial prefix); between the thresholds the order is constant. Choose r arbitrarily close to 2^(1/3), where the two peaks tie. For comparison, simultaneous dyadic balanced scaling with m_j=h_j has dense overhead 8, though the same sequence sampled only at their capacities retains leading overhead 1.

[Atlas A06](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates compatibility from cost. Here both rails remain separately valid under nesting, but the relative phase determines when their costs are paid. A single-factor jump bound misses the necessity of discharging the other factor before its capacity expires. This is a result for finite marked local models, not an ordinary Aut tower or a finite-table halting reduction.
