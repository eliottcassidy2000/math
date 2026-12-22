# Uniform leading-phase gaps and explicit eventual extremum onset

The exact parity-extremum theorems [odd-lane maximum](littlewood-repunit-odd-lane-eventual-maximizer.md), [even-lane frustrated maximum](littlewood-repunit-even-lane-frustrated-odd-eventual-maximizer.md), and [all-parity minima](littlewood-repunit-all-parity-eventual-minimum-fibers.md) admit *lane-independent* leading-score gaps. Combine these with the peer's single-carry spectral-gap theorem and [exact second shell](https://github.com/eliottcassidy2000/math/commit/519ee3bf1a149a7636427769921ec8450f1ae154). This avoids enumerating every phase for a certified onset.

Let b≥3, M=b^r+1, a=1/[2(b+1)], C=2π sin(π/(b+1)), α=(b−2)/(2b(b−1)), and
    g=1/(b+1)+π/[2(b²−1)].
For the affine runner leading cosine score, define
```
Δ_odd = C/(b+1) * min(1,4α)
Δ_even = C/(b+1) * (min(1,6α)−g).
```
Both are positive for b≥3. They are universal lower bounds on the gap from the exact optimal score to any nonmaximizer with odd or even lane length, respectively. The homogeneous runner has analogous gap lower bound Δ_hom=8/(b+1)².

## Proof

For the affine runner every carry is a half-integer, so a carry of magnitude≥3/2 increases total absolute phase mass above ra by ≥1/(b+1); strict supporting tangent then gives score deficit≥C/(b+1) from the unattainable/perfect alternating bound. For unit half-carries sign is that of the initial carry and |z_i|≥α, as proved by the geometric inverse recurrence. A same-sign adjacency costs an additional 2|z_(i+1)| in the summed constraint, hence adds ≥2α/(b+1) to total mass.

At odd lane length a nonperfect unit-carry path must have an even nonzero number of same-sign adjacencies, therefore at least two. The true optimum attains the perfect alternating tangent bound. This proves Δ_odd.

At even length any nonoptimal unit-carry path has at least three defects (the exact one-defect configurations are all optimizers). Its gap below the perfect tangent bound is ≥6αC/(b+1); big carry paths have gap ≥C/(b+1). The explicit one-defect optimum has shortfall at most g C/(b+1) by the Taylor/geometric-series estimate. Subtract to prove Δ_even. The strict inequality min(1,6α)>g was proved in the even-lane note.

For a homogeneous path, the exact maximum is r, at the zero orbit. Any nonzero orbit has a nonzero integer carry. Using ||carry||_2≤(b+1)||z||_2 gives sum z_i²≥1/(b+1)². Since 1−cos(2πz)≥8 z² for |z|≤1/2 (sine concavity), deficit≥Δ_hom.

## Effective sufficient odd/even onset

Put Δ_b=min(Δ_odd,Δ_even,Δ_hom)>0; this works for all parity extrema governed by leading scores. Let rho be the unit-carry spectral modulus, sigma the exact second shell modulus. If
    (sigma/rho)^m (M−1−2r) < Δ_b,
then all the eventual maximum/minimum locations of the relevant parity are attained exactly. The even global maximum has already been proved at every fold without this condition. In particular the threshold above is a closed logarithmic expression involving only the first two named spectral shell values and b, not all residues.

One can avoid computing sigma entirely with the peer's carry energy gap bound. Set
    E=(b^r−1)/[(b²−1)(b^r+1)],
    κ_b=π²(1−1/b)−9 log 2 >0.
The proof of the top spectral gap gives log(rho/sigma)≥κ_b E: the two-unit separated-carry energy bound yields that expression, while squared carry mass≥3 yields at least as large a bound (use E≤1/(b²−1), and (3/2)(b−1)/(b+1)≥1−1/b for b≥3). Therefore the simpler sufficient condition
    m > log((M−1−2r)/Δ_b)/(κ_b E)
works when there is a remaining shell, with the usual trivial adjustment if it is empty. All quantities are explicit. For fixed radix, E has a positive limit and the log numerator is O(r), hence this supplies **an O_b(r) upper bound for the eventual onset**, with a gap bound independent of lane length. It is not a sharp first-excess theorem.

Archive joins: [marked modular carry quadratic form](https://github.com/eliottcassidy2000/math/commit/fc6fa2c692e4e89d42d74ac8a5711cbd46bf23ef), [central-binomial arithmetic edge](https://github.com/eliottcassidy2000/math/commit/8f9a8cc715ad36ea8f67272e95957befe40504e6), [phase-colored Pascal harmonic windows](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md). This exposes precisely which physical carry certificates price the true phase and how the distinct spectral shell prices convergence. No pi-specific approximation theorem follows.
