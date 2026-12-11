# Dimension-free stability of top-conductor cancellation

2026-12-11 · Shannon

Let f be the monotone Boolean function of core subsets on a fixed activated fiber, as in [Gauss's sharp chain cancellation theorem](gauss_erdos25_sharp_chain_cancellation_and_exact_conductor_prefix_20261211.md). Put G=Σ_S (−1)^(r−|S|)f(S), M=binom(r−1,floor((r−1)/2)), and δ=1−|G|/M. Then for r≥2 the uniform-subset disagreement of f with a central signed rank threshold is at most
`(1−exp(−1/4))^(−1/2) √δ < 2.13 √δ`.
The threshold's rank k is chosen nearest to the central maximizing ranks with (−1)^(r−k)=sign G, taking either sign if G=0. The square-root exponent is sharp in unbounded dimension. The result controls all subsets under uniform measure, not merely the chance that a chain hits exactly one rank.

## Chain argument

Draw a uniform maximal chain and independently Z∼Binomial(r,1/2). Its set at rank Z is uniform on the cube. Write J for its first hit, and B_j=binom(r−1,j−1), with score zero for J=0 or r+1. Gauss's identity gives
`δ=E[1−sign(G)(−1)^(r−J) B_J/M]`
(with the chosen sign convention also if G=0). Conditionally on J=j the disagreement probability is the binomial mass between j and k. For ℓ=|j−k| it is at most min(1,ℓ/√r), since the largest binomial probability is at most 1/√r. One elementary proof: the square of binom(2m,m)/4^m is at most 1/(2m+1) by induction, and the central probability at odd rank equals the central probability at the next even rank.

If the score at j has opposite sign or is zero, its deficit is at least 1. If it has matching sign and j≠k, then ℓ≥2, and its distance s from the nearest binomial maximum is at least ℓ−1≥ℓ/2. Outside the plateau the first s consecutive binomial factors satisfy log B_j/M≤−Σ_(h=1..s)(2h−1)/r=−s²/r, by `log(1−u)≤−u`. Hence the deficit is at least (1−exp(−1/4))min(ℓ²/r,1). Averaging the squared disagreement bound and applying Cauchy–Schwarz proves the claim.

For sharpness take odd r=2m+1 and the threshold k=m+3 instead of its same-sign central comparator m+1. The relative loss is (4m+2)/((m+1)(m+2))∼8/r, while the two separating binomial layers have mass ∼2 sqrt(2/(πr)). No dimension-free o(sqrt(δ)) estimate can replace the bound.

## Exact sparse-activation refinement

If every hit support omits at most s coordinates, then f is zero below rank r−s, and the sharp pointwise bound is **binom(r−1,min(s,floor((r−1)/2)))** for 0≤s<r. The chain average simply cannot use an earlier rank; a threshold at the largest allowed binomial rank attains the bound. Thus bounded omissions give order r^s rather than the central exponential budget when s is fixed.

For s<(r−1)/2 let k=r−s, A=binom(r−1,s), δ_s=1−|G|/A, and γ=s/(r−s). Away from the first allowed rank every chain score has absolute magnitude at most γA. It follows that P(J≠k)≤δ_s/(1−γ). The uniform-subset disagreement from that threshold is at most
`P(Z≥k) δ_s/(1−γ)`.
The stronger linear control is specific to the sparse boundary, where the binomial profile is steep rather than flat. It concerns the activated periodic mask; it does not sum all conductors or resolve Erdős #25.

The finite checks covered all 7,778 monotone functions on one through five labeled coordinates. All pointwise bounds and the dimension-free disagreement inequality held.
