# Randomizing the leaf count turns the labelled tower's lattice law into a Gamma law

First choose a leaf total (n) uniformly from (1,\ldots,N), then choose a uniform labelled set partition of those (n) leaves. Let (H=2) be the two-stage event and let (a) be its first merger arity. Write (R_ne^{R_n}=n) and (b_n=e R_n-\tfrac12\log(2\pi eR_n)) for the fixed-size phase center. Then

    Pr(H=2) ~ (log N)^2/(2N).
Given (H=2), the pair ((\log n/\log N,\ a-b_n)) has an independent limit:
* the first coordinate has density (2u) on ([0,1]);
* the second coordinate is (-\log G), where (G\) is Gamma of shape two and rate one.

More precisely (\{b_n\}) has the tilted limiting density (\Phi(\theta),d\theta) and is independent of the first coordinate. In particular the phase is **not** uniform after conditioning. The Gamma limit comes from averaging the tilted phase jointly with the lattice arity, not from averaging the conditional arity distributions with uniform weights.

## The microscopic fixed-size kernel

Use [the fixed-size phase law and its proof](https://github.com/eliottcassidy2000/math/blob/6750219b9d586ad8ff4177bb6a2af9f0dc66c06a/research/marked-tower-labelled-partitions-fixed-size-periodic-asymptotic.md). Before conditioning on (H=2), the mass at arity (\lfloor b_n\rfloor+j) equals (R_n/n) times

    F(θ−j) + o(1),    F(t)=exp(2t−exp(t)),    θ={b_n}.
The error is uniform for bounded offsets, and the total tail beyond a growing bounded offset is negligible at the same (R_n/n) scale, uniformly in phase, by the local envelope and geometric tail bound there. This lets one insert any bounded continuous test (g(a-b_n)) and use the continuous periodic function

    Ψ_g(θ)=Σ_j F(θ−j) g(j−θ)
as the resulting fixed-size profile. The sum converges uniformly, and the profile is periodic by reindexing. Taking (g=1) yields (\Phi). One can also multiply by a continuous periodic test of the phase to retain it as a mark.

## Weighted phase averaging

Put (s=\log n). Consider the smoothly interpolated center (b(e^s)\), where (R+\log R=s). Then

    R = s+O(log(s+2)),
    d b(e^s)/ds = (e−1/(2R)) R/(1+R) → e.
For a bounded continuous periodic profile (\Psi), unit intervals in the **phase coordinate** each integrate the same average. With (v=b(e^s)), one has (ds/dv\to1/e) and (v/s\to e). Consequently for every fixed (0<u\le1),

    Σ_{n≤N^u} (R_n/n) Ψ({b_n}) / (log N)^2
       → (u²/2) ∫₀¹ Ψ(θ)dθ.
Indeed the sum and the (s)-integral agree up to (o((\log N)^2)) by uniform continuity of the periodic profile and vanishing mesh (\log(n+1)-\log n); the new weight (R(ds/dv)) is (v/e^2+o(v)). Summing whole phase intervals evaluates the leading term, with an end interval contributing only (O(\log N)). Fixed-size kernel errors also sum to (o((\log N)^2)) by their uniform bound on the late tail and neglect of finitely many small (n).

Finally unfold the phase integral:

    ∫₀¹ Ψ_g(θ)dθ = ∫_R F(−z) g(z) dz.
With (G=e^{-z}), the last density becomes (G e^{-G}\,dG), of mass one. This proves both the scalar rate and the independent limits. The phase marginal on its own instead has density (\Phi), whose mean is one. This separates fixed-size lattice effects from genuinely smoothed observations, just as the [aperture phase of a Rule 90 strip](https://github.com/eliottcassidy2000/math/blob/f1f94de8b4f9c64977403cc2199ee79541f29259/research/weil-rule90-aperture-tail-sharp-fibonacci-reset.md) can affect an initial read while a later projection erases it. The tower result is for the labelled one-level mark model only.
