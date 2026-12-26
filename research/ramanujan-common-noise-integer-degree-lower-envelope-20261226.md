# Shared-noise tree: universal integer-degree lower envelope

Companion to [bias path upper construction approaching 1/12](https://github.com/eliottcassidy2000/math/commit/98b201bfcabcbac308f70c5b612afb1b22bc0570). The elementary 1/16 lower bound used only total variation of reference divergences. Individual degrees yield a sharper exact relaxed optimum.

For any tree on even n, assign b_i=n−1−2i, i=0,...,n−1, and let q_e be the cut current for this signed demand. At each vertex Cauchy gives b_i²/d_i ≤ Σ_{e incident i}q_e², where d_i is its tree degree. Thus 2Σ q_e² ≥Σ b_i²/d_i. We retain the integer condition d_i≥1, Σ d_i=2n−2, dropping all further assignment geometry.

Write x_i=|b_i|/n. For any τ>0 and each integer d≥1,

x²/d ≥ min_{a∈positive integers}(x²/a+τ²a)−τ²d.

The minimizer jumps from d to d+1 at x=τ√(d(d+1)), since the difference of objectives is τ²−x²/[d(d+1)]. Take

τ=2/(√2+√6+√12)=0.2729330299802455.

The three jump points in [0,1] are x_1=.38598559, x_2=.66854666, x_3=.94546775, and τ√20>1. The minimizing degree function d(x) therefore has mean

∫_0^1 d(x)dx=4−τ(√2+√6+√12)=2.

The empirical magnitudes x_i converge to uniform [0,1], and all functions in the dual inequality are piecewise continuous, so dividing by n and taking the limit gives

liminf Σ q_e²/n³ ≥ (1/2)∫_0^1 x²/d(x)dx
= 1/24 + τ²/3
= **0.06649747961806586...**.

The integral identity follows by telescoping the four intervals:
∫ x²/d = (1/3)(1/4 + Σ_{d=1}^3 x_d³/[d(d+1)]) = 1/12+2τ²/3.
This is sharper than 1/16=.0625. The optimum of this relaxed degree budget is attained asymptotically by rounding the four degree populations, which differ from their desired total degree by O(1). It need not attain the true current risk, because equality in vertex Cauchy simultaneously would constrain adjacent currents and graph arrangement.

For common chord reconstruction the actual tree edge coefficient is q_e−η_e with |η_e|=1. Reverse triangle inequality on the two edge vectors gives ||q−η||₂≥||q||₂−√(n−1). Therefore the leading lower bound also holds for the actual shared-mode squared error (the chord contribution is additional nonnegative energy).

Together with the constructive upper bound, the unknown optimum under a quadratic iid-cost requirement lies in [0.06649748,1/12] at the leading scale. The degree budget suggests a new design: low magnitudes below .386n favor leaves, midrange up to .669n degree two, higher up to .945n degree three, and top magnitudes degree four. To approach the lower envelope a tree must match signed currents, not just these proportions; high-degree ports cannot be chosen independently of the destination magnitudes.

Archive: [six-site double-stars](https://github.com/eliottcassidy2000/each-problem/commit/e4d64cd65f2f6f6734580dc9dc136218de00f4d7) retain signed cut currents; [iid tree optimum](https://github.com/eliottcassidy2000/each-problem/commit/e7bed0de3229f211867740c30703ab42e74a2617) retains Wiener cost, [L1/L2 staircase](https://github.com/eliottcassidy2000/math/commit/1a47d76a359e1c1706cc1eda5e5a8c626fcab915) distinguishes scalar norms. This is a lower envelope for the real reconstruction problem, not a tournament Hamilton result.
