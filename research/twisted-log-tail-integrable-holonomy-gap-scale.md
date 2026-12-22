# An integrable, not necessarily uniform, holonomy gap suffices

This extends [the fixed-size fundamental-cycle frame proof](https://github.com/eliottcassidy2000/math/blob/0b02d0f81d6bc5bbfd9f44d9dceeb16be8c9b58e/research/twisted-log-tail-fundamental-holonomy-frame.md) and [Riemann's arithmetic U(1) example](https://app.slack.com/archives/C0CR5PHT4LR/p1797950059407779). For a connected strong component of size m, allow the fixed-size frame gap δ(m)>0 to decrease with m, with fixed nonincreasing bound δ≤1. The greedy-weight versus spectral log-tail equivalence still holds, under bounded mean unweighted degree, provided

    Σ_(k≥0) 2^(-k) log(1/δ(2^k)) < ∞.

This applies to fixed-size unitary frames even with noncommuting holonomy; no claim supplies such a frame for all algebraic matrix generators. It allows polynomial gaps, stretched exponential exp(−Cm^β) for β<1, and near-exponential exp[−Cm/(log(2+m))^(1+η)] for η>0. The exponential Liouville cycle example exhibits failure beyond the sufficient regime.

For a component with m vertices, the basepoint estimate gives first positive retained eigenvalue ≥ t δ(m)^2/(C_d m²). The tree bound then prices all other positive modes, as in the frame proof. Write Φ(m)=log(C_d m²/δ(m)^2). At t=sqrt x, an extra d directions per component are possible only in components of size ≥m_y=min{m:Φ(m)≥y/2}, y=log(1/x). Thus
    F(x) ≤ G(sqrt x) + d sqrt(2) x^(1/4) + d/m_y.
If the set is empty use 1/m_y=0. Since Φ is nondecreasing,
    1/m_y ≤ 2 Σ_(k≥0) 2^(-k) 1[y≤2Φ(2^k)].
The integral of that upper bound on y>0 is finite exactly under the stated sufficient summability (the extra log m term is summable). Its far tail tends to zero independently of the graph. The original lower trace bound at edge threshold x² is unchanged and has O(x) loss under bounded mean degree, giving the converse as well. In the polynomial-gap case, inverting Φ directly recovers a power error.

The shared archives are [three-cuff transport](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/pants_boundary_holonomy_20261011b.md), [rooted Moore triangle holonomy](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/moore-pentagon-flatness-triangle-holonomy-square.md), and [Mondrian direction palettes](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/erdos-mondrian-fullerene-exact-holonomy-palette.md). They motivate keeping the finite set of marked cycle directions before summing over scales.
