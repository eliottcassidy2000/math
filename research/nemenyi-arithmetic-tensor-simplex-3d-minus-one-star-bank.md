# A signed star sum forces the full simplex with 3d−1 caps

Let m≥d+1, d≥2 and n odd, n≥4m−5. Keep the reference defect (m−d)δ₀+Σδ_(e_i) in [the original simplex model](./weil-arithmetic-tensor-orbit-caps-force-full-simplex.md). The following **3d−1** singleton-good-edge caps, each set at the reference's Fourier magnitude, suffice:
```
d axis forms x_i;
two forms (m−1)x₁+x_i and x₁+(m−1)x_i for each i>1;
one signed sum −x₁+x₂+⋯+x_d.
```
The only passing defects are point masses and translates of the reference and its inversion. This reduces [the 4d−2 tree bank](./weil-orbit-caps-chromatic-polynomial-and-linear-simplex-bank.md) by d−1, and saves one beyond the 3d cycle-and-path general bound (not the special d=3 construction). The claim uses inversion orbits for arbitrary admissible odd n. It also works on actual doubling orbits for prime n: different support sets cannot coincide under scalar multiplication; on one edge the slopes m−1 and its inverse differ since (m−1)²≠1 mod n. In dimension two the signed sum has slope −1, different from both. Each selected nonzero orbit admits one good edge and at least one missing edge. All reference magnitudes are positive (the projected target phase support lies in an arc shorter than a semicircle).

## Proof

Use the pair deficit D=Σ_(u<v) λ(r_u−r_v), with λ(s)=2−2cos(2πs/n). The axis argument of the source gives either an inactive coordinate or a single named unit atom at sign ±1 after subtracting each coordinate's majority value. We can label the m units temporarily, including units sharing a site.

On each star edge, the two large-coefficient forms force joint inactivity or joint activity. With both active they reject distinct atoms of opposite signs and the same atom with equal signs, by the existing pair-deficit comparisons. The allowed alternatives are distinct atoms of equal signs, or the same atom with opposite signs. For the latter the large-coefficient projections are supported on 0 and ±(m−2); their deficiency (m−1)λ(m−2) is strictly less than the reference (m−2)(λ(m−1)+λ(1))+λ(m−2). We do not impose the old x₁−x_i pair cap to remove that alternative.

If the star is active, invert globally so the root's sign is positive. Every negative leaf is therefore on the root atom, and every positive leaf is on some other atom. Say there are t negative leaves and the positive leaves occupy blocks of sizes b_j, adding to d−1−t. The final signed sum projects to −1−t at the root atom, b_j on the positive blocks, and zero on all other units. The reference projects to one −1, d−1 ones, and m−d zeros.

First start with the reference projection and move t of the +1 values to zero, decreasing the root by one each time. In a move from root −a and one site 1 to root −a−1 and that site 0, their own distance stays a+1. For another site z∈{0,1}, its root term increases by λ(a+z+1)−λ(a+z); its other term falls by at most λ(1). The increment strictly exceeds λ(1) because λ is strictly discretely convex over the relevant distances, and a≥1. There is at least one other site since m≥3. Thus every opposite leaf incurs a strict increase.

Next aggregate the remaining ones to realize the b_j. Each step sends (s,1) to (s+1,0) with s≥1. The contributions against every other site cannot decrease by discrete convexity, and the moved pair's distance increases by 2, with strictly greater λ. All absolute differences throughout are at most d, and λ's discrete convexity at interior integers follows from cos(2πs/n)>0 for |s|≤d−1<n/4. Hence a positive-leaf collision also incurs a strict increase. The signed sum can therefore pass only if t=0 and every positive leaf occupies its own atom. Then one has exactly the desired simplex. Inactive stars give the point masses.

## Finite cross-check

Directly enumerating every axis-labeled possibility (1+2m)^d for d=2,…,5 and m=d+1,d+2 checks 1,176,060 assignments at n=4m−5. In each panel the number passing is exactly 1+2m(m−1)…(m−d+1), before forgetting the temporary atom labels. This finite check is supplementary; strictness and all n are handled by the proof.
