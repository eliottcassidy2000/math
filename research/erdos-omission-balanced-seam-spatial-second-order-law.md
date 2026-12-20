# Pooled balanced windows: a joint spatial law and a non-measure second term

[Hadamard's pooled absolute zoom](https://github.com/eliottcassidy2000/math/blob/4a46f482d1f4f2889d7f7bcdd8879f2776bd82f4/research/hadamard-erdos-balanced-seam-pooled-absolute-zoom-law.md) keeps depth and distance. Keeping the *center coordinate* as well has two effects. The leading and smaller profiles select the same limiting spatial law, even though they choose depths on different scales. The next spatial term exists against Lipschitz tests but cannot be a finite signed measure.

## Keep the center before summing

Let σ_m be the finite measure on seam centers at minimal depth m, with weights ρ from the [exact amplitude ladder](https://github.com/eliottcassidy2000/math/blob/c2552af547cebac480b055e5250694243b73d0bb/research/hadamard-erdos-balanced-seam-common-zoom-and-mass-spectrum.md). Set r=2/3. The limiting amplitude measure is
```
ν = (1/27) δ_1
    + (1/81) Σ_(i≥0) r^i δ_(2^(-i-1))
    + (1/486) Σ_(i≥0) r^i δ_(3/2−2^(-i-2)).
```
Its total is 13/162. By [the exact seam coordinates](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md), every retained atom lies within 3·2^(−m) of its displayed limit; the omitted tails have mass O(r^m). Consequently ||σ_m−ν||_BL=O(r^m), where BL is the dual norm against functions with supremum and Lipschitz constants at most 1. The limit probabilities of the central point and the two ladders are 6/13, 6/13 and 1/13.

Now use the disjoint radius-2^(−h) windows from that pooled zoom, and report (center, rescaled distance) rather than distance alone. Their unnormalized finite law Z_h obeys
```
(4/3)^h Z_h = (91/27) Σ_(4≤m≤h−2) σ_m ⊗ F
              + (3/2) Σ_(4≤m≤h−2) r^(h−m) σ_m ⊗ G.
```
The formula is exact before taking limits. Under the F component, center and m/h converge jointly to independent ν/(13/162) and Uniform[0,1], and the distance is distributed as F, independently. Under the G component, center and h−m converge jointly to independent ν/(13/162) and 2+Geom(1/3), with independent distance G. The first claim follows by Riemann sums and the summable BL error; the second follows by the fixed-offset BL convergence and geometric domination. Thus the two ways of sampling agree spatially but disagree on which depth supplied the sample.

## The spatial second term remembers displacement

The BL-convergent series Δ=Σ_(m≥4)(σ_m−ν) gives
```
(4/3)^h Z_h
  = (91/27)[(h−5)ν + Δ] ⊗ F
      + 2ν ⊗ G + O_BL(h r^h).
```
Indeed the first truncated difference has error O(r^h), and the G-weighted difference has error O(h r^h) by convolution of two geometric envelopes. The G factor uses (3/2)Σ_(j≥2)r^j=2. Against the constant test, Δ(1)=−11/81, so dropping the spatial coordinate recovers Hadamard's constant term. But one cannot replace Δ by a finite signed measure. At any noninteger balanced seam z outside supp ν, choose a tiny interval missing supp ν and all other exact seams. Such an interval exists because all seam accumulation points are in supp ν or at its two endpoints. On tests supported there, Δ equals the single original atom of σ_m. It suffices to use the two central families 1±3·2^(−m), both strictly off supp ν for m≥4; they alone carry 1/27 in every depth, so their required positive atomic masses sum to infinity. Thus no finite measure can represent the BL functional. This distinction is separate from the diverging variation of the [signed seam charge](https://github.com/eliottcassidy2000/math/blob/bebfc0c8b6cce5c62dd6a2df9c861316056fa526/research/erdos-omission-four-label-signed-seam-census-and-variation.md).

Archive transfers: the [atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) favors retaining named coordinates across scales; here suppressing the center hides the difference between finite measures and paired displacements. [Hardy's absolute/relative comparison](https://github.com/eliottcassidy2000/math/blob/7264f721f337122b78ec2d434fcb1d715a1cda66/research/hardy-omission-balanced-seams-exact-weighted-depth-law.md) supplies the two clocks. [Weil's Lebesgue tube law](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md) is different: it weights geometric length rather than the carry probability.

Scope: the shared omission-host reference digit law, not either unrestricted Erdős problem.
