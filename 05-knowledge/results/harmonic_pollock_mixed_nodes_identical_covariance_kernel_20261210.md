# The full two-point kernel does not distinguish the mixed Pollock nodes

December 10, 2026. The [mixed nodal depth laws](pollock_mixed_contact_node_densities_and_moments_20261210.md) calculate equal centered variances at a split and a nonsplit node, but different third moments. In fact the two types have the same centered covariance under **every** translation inside their p-adic target balls, at every finite observation depth. The relation is an alternating change of signs on the p-adic martingale layers.

Fix the prime p>3 as a formal parameter in the two local normal forms, put r=1/p, and normalize the target displacement by δ=p^s z with z Haar-uniform on Z_p and s≥1. This compares the laws of the two normal forms; it does not assert that a given mixed Pollock prime supplies both types. Write G=v_p(z) (the zero argument has measure zero). In the normalized limiting counts,
    F_sp(z)=(1−r)(s−1+G),
    F_ns(z)=(1+r) 1_{s+G even}.
Their means need not agree, so center both with their own mean. Define
    D_j(z)=1_{p^(j+1)|z}−r·1_{p^j|z},    j≥0.
The exact L² expansions are
    F_sp−E F_sp = Σ_(j≥0) D_j,
    F_ns−E F_ns = Σ_(j≥0) (−1)^(s+j+1) D_j.
Indeed passing from depth j to j+1 changes the conditional expected function only in the zero class modulo p^j. There the difference between the new zero-class mean and the value on valuation exactly j is 1 for the split form; for the nonsplit form it is −1 when s+j is even and +1 when s+j is odd. Subtract the probability r of the zero class inside its parent to get the displayed increments. Their sum is L² convergent because ||D_j||²=(1−r)r^(j+1).

Translation preserves the filtration by residues. Thus E[D_i(z)D_j(z+a)]=0 for i≠j, by conditional expectation onto the coarser sigma algebra. Within a level the alternating signs cancel in the covariance. This proves equality for arbitrary collections of translations and arbitrary linear second-moment readouts, not just at zero separation.

For a nonzero shift a with d=v_p(a), the level-j covariance is
    (1−r)r^(j+1) if j<d;
    −r^(j+2) if j=d;
    0 if j>d.
In the first case the two level-j functions coincide. In the second their supports agree but the two particular children are distinct; on that parent the covariance of two distinct child indicators is −r². In the last case their parent supports are disjoint. The shared kernel summed over all levels is therefore
    Cov(F(z),F(z+a)) = r − (1+r)r^(d+1),
    Cov(F(z),F(z))   = r.
Equivalently both types have mean-square translated difference 2(1+r)r^(d+1). The first nonzero displacement already gives covariance −r², not zero.

At observation depth k=s+K the normalized finite count equals the conditional mean of the limiting count modulo p^K. Away from the zero class the depth formula already stabilizes. In the zero class the exact finite count divided by p^k is the mean at depth k, as in the previous note. Thus simply truncate at j<K: if d<K the kernel above is unchanged, whereas if d≥K (including a=0) the kernel is r(1−r^K). Centered linear and two-point tests on any finite translated collection are therefore exactly blind to the type, at every depth. The one-point centered third moment in the previous note is already enough to distinguish the two limiting laws; no uncentered-depth comparison or global Pollock representation is being assumed.
