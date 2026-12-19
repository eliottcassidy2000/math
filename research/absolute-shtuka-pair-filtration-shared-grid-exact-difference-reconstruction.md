# Reconstructing a pairwise filtration difference from shared-grid energy

## Source interface

At the pinned source [M49636, lines 14–19](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49636.lean#L14-L19), the finite pair measure ν of two filtrations x,y has quadrant tails val(x.step(a) ∧ y.step(b)). The default rounding in [M59505, lines 38–43](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L38-L43) samples x.step at the next grid point. The pair-measure construction uses positive slice differences in [M74361, lines 49–68](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M74361.lean#L49-L68). These are source-verified interfaces, not claims that this new decoding argument occurs in Lean.

Write X,Y for the two coordinates under ν, a finite measure, and assume ∫(X−Y)² dν<∞. The exact result below requires no joint measure across three or more filtrations. It can be applied edgewise to a tournament of marked pair comparisons: reversing the marked edge negates the reconstructed difference. It does not reconstruct the whole object.

## Exact forward and inverse laws

For grid width δ>0 and shared phase θ∈[0,δ), put Q(x)=θ+δ floor((x−θ)/δ). Indeed {Q(X)≥a} is {X≥θ+δ ceil((a−θ)/δ)}, exactly the source tail convention, so rounding pushes the pair measure forward by (Q,Q).

For a chosen relative shift b, let E_b(δ) be the phase average of ∫(Q(X)−Q(Y+b))² dν. Put d=X−Y−b, r={d/δ}. For fixed X,Y, the rounded difference is either δ floor(d/δ) or one grid unit more, with masses 1−r,r under the uniform phase. This follows by translating the shared phase by Y+b modulo δ. Consequently
```
E_b(δ) = ∫d² dν + δ² ∫r(1−r) dν.
```
The correction is nonnegative, at most δ²ν(ℝ²)/4, and the unrounded energy E_b(0) is the fine-grid limit. Common-phase rounding preserves mean absolute difference exactly: the two possible values have the same weak sign, so averaging the absolute values gives |d|.

**All positive scales at b=0 determine the unsigned difference law, and one additional fixed b≠0 determines the signed law.** To see the first assertion, for t>0 use δ=2π/t and set
```
F_b(t) = π² (E_b(δ)−E_b(0))/δ²,
A_b(t) = ∫(1−cos(td)) dν.
F_b(t) = Σ[n≥1] A_b(nt)/n²,
A_b(t) = Σ[n≥1] μ(n)F_b(nt)/n².
```
The first relation is the absolutely convergent Fourier series of the periodic function r(1−r); the second uses divisor cancellation, with absolute interchange bounded by 2ν(ℝ²)ζ(2)². The truncation error after N inverse terms is ≤π²ν(ℝ²)/(4N), since the integrand r(1−r) is at most 1/4. With known total mass, obtain cosine transforms C_b(t)=mass−A_b(t). At b=0 this is the Fourier transform of the symmetrized signed law. For b≠0,
```
C_b(t) = cos(tb) C_0(t) + sin(tb) ∫sin(t(X−Y)) dν.
```
Solve off the discrete set sin(tb)=0 and extend by continuity. The resulting characteristic transform determines the finite law of X−Y. A single unshifted energy cannot recover orientation: swapping the two opposite marked edges leaves its entire spectrum unchanged.

## What this ledger keeps

The floor-grid energy is a scalar per scale. Two families of those scalars, with one marked shift, preserve the full signed difference distribution without assuming a three-way coupling. They forget the common translation of X,Y and do not recover the whole pair measure. For example, (X,Y)=(0,0) and (X,Y)=(1,1) have identical two-family energy reads. Comparison near tb∈πℤ is ill-conditioned; uniqueness by continuity is not a uniform noisy inverse there. The finite-truncation bound is for the cosine reconstruction, before dividing by sin(tb).

This completes an exact analysis of one source rounding sector. It establishes neither an all-prime lattice gluing nor any height or nonvanishing theorem.
