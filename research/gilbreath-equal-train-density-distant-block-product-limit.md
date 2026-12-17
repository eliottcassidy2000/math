# A distant copy creates a genuine two-angle density constant

In the [equal-step density law](https://github.com/eliottcassidy2000/math/blob/f22211801b5ea9c4d1723b84fc0406c933840525/research/ramanujan-gilbreath-equal-step-train-density-second-term.md), write G_H(t) for the largest circular gap of {ht mod 1:h∈H}. If |H|=s, the density coefficient is C_H=∫₁ˢ −log P(G_H>1/u) du (extend the integral wherever the integrand is zero). This note concerns that geometric coefficient only.

Fix a nonempty integer pattern H, translate it to have min H=0, and let H_D=H∪(D+H) with D→∞. Define G_ind(t,v) from the circle points {ht}∪{v+ht}, with t,v independent uniform on the circle. Then
```
C_(H_D) → ∫₁^(2s) −log P(G_ind>1/u) du =: C_(H,H)^ind,
C_(H,H)^ind > C_H.
```
For s=1 the exact added coefficient is log 2. Here the independence is between the new translation phase and the internal pattern phase, **not** between the two internal configurations.

## Proof

Couple a uniform T on the circle to a new T′ in the same interval of the D equal subintervals. Draw an independent U and V uniform on [0,1), independently of a uniform index j∈{0,…,D−1}; set T=(j+V)/D, T′=(j+U)/D. Then DT mod 1=V, (T′,V) is independent uniform on the torus, and |T−T′|≤1/D. The configurations giving G_(H_D)(T) and G_ind(T′,V) differ by at most W/D per marked point, W=max H. Largest empty arc length changes by at most twice that: discard two strips from an empty arc, or use symmetry for the reverse inequality. Except on finitely many affine polygon boundaries, G_ind equals one of finitely many affine functions. Each comes from a pair of distinct marked sites and has a nonzero coefficient (either a nonzero label difference or a ±1 coefficient of v). Thus there are no atoms; by slicing against a coordinate with nonzero coefficient, the distribution has bounded density. The coupling implies uniform O_H(1/D) convergence of tail probabilities.

The logarithm near u=1 needs a separate guard. Put δ=1−1/u. Take t in [0, δ/(8 max(1,W))] and v in [0,δ/8]; both blocks then fit into an arc of length ≤δ/4, so the gap is >1/u. The independent mass is ≫_H δ². On the graph v={Dt}, if the t interval spans at least one period, its whole periods contribute ≫_H δ²; if it spans less than one period, the initial segment of length min(δ/(8 max(1,W)),δ/(8D)) contributes ≫_H δ². This uniform bound controls the initial interval of u-length D^(-1/2) by O_H(D^(-1/2) log D). On the complement, use the uniform tail error divided by the lower probability ≫_H δ² and integrate, paying O_H(D^(-1/2)). Hence the limit even has rate O_H(D^(-1/2) log D).

Adding a second block cannot increase the largest gap. Strictness follows by taking t close to 0 and v close to 1/2: the old gap is >3/4 and the new gap is <3/4 on an open rectangle. This strict probability loss persists for an interval of thresholds near 3/4, hence a strict increase of the logarithmic integral. If s=1 the largest gap is max(v,1−v), whose tail at 1/u is 2(1−1/u) for 1<u<2; elementary integration gives log 2.

The archive mechanisms are the [tight four-block repeat test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repeated-modular-block-largest-circular-gap.md), [shared incidence before projection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [the unclipped translated profile normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unclipped-translated-profile-exact-start-count-cancellation.md). The layer that becomes independent is a translation phase; overlap of the two internally identical charts is not erased. This is not a least-period result and supplies no actual prime pattern.
