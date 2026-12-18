# The integer cost residue survives a 1/k price tie perturbation

Fix a finite repeatable verifier with strictly positive base prices c, and let B_c(k) be its optimal integer cost at demand k. Let τ be the fractional unit cost and F the compact fractional optimal face at demand one. Write g for the gcd of the positive levels of the primitive c-optimal rays. Then for bounded price directions u, uniformly as k→∞,

    B_(c+u/k)(k) = kτ + δ_(k mod g) + min_(y∈F) u·y + O(1/k).

Here δ is the eventual cost defect at the base prices. In particular the integer defect above the *perturbed* fractional cost tends to the same δ, uniformly on bounded sets of perturbations. This separates the arithmetic cost residue from the face selected by the price move. More geometrically, the normalized convex hull of all base-price optimal integer covers is within O(1/k) Hausdorff distance of F, even on nonzero-defect residues.

## Use a finite menu, then keep only tied anchors

Take the [one-ray anchor formula](https://github.com/eliottcassidy2000/math/blob/89e589f7326ff95587867955d22f17dbd30a4ff1/research/heraclitus-weighted-verifier-one-ray-anchor-menu.md). There are finitely many normalized positive rays y_r=v_r/q_r. Let R be those in F. At costs c+u/k with u bounded, no other ray can be optimal for k large: the finitely many nonzero base slope gaps are bounded away from zero, and positive base prices keep the zero-level coordinate rays from affecting the fractional optimum. Consequently the perturbed fractional slope is exactly τ+(1/k) min_F u·y.

For each ray in R, the anchor formula has a fixed finite set of eligible demands j≡k mod q_r below a bound independent of prices. Its anchors can be capped coordinatewise at j: replacing any multiplicity above demand j by j preserves all 0–1 cover tests, and strictly positive prices prevent such an excess in an optimum. At the base costs the minimum anchor excess c·x−jτ is B_c(k)−kτ for every r∈R by the anchor theorem. That quantity is eventually periodic with every q_r, so also with their gcd g (use a finite Bézout combination sufficiently far out on the tail). Denote it by δ_(k mod g).

At the perturbed cost the translation of an anchor x at j along r has cost exactly

    kτ + c·x−jτ + u·y_r + (1/k)u·(x−j y_r).

Within one ray's finite anchor set no anchor with strictly larger base excess can beat a base-minimizing anchor once k is large: the finite nonzero excess differences have positive minimum, while the last term is uniformly O(1/k). This applies simultaneously for all residues, rays, and bounded u. Take the minimum over tied anchors and all rays in R. It is legitimate to do so even when a ray is not perturbed-optimal: all translations are feasible, and the anchor theorem supplies one attaining translation for a perturbed-optimal ray. The displayed asymptotic follows.

The same argument shows that a perturbed optimum can be chosen among *base-price* optima, since its anchor excess is δ and its ray lies in R. Subtract B_c(k) from the displayed asymptotic: the result is the minimum of u·x/k over base-price optimal integer covers. The uniform bound on the unit sphere is precisely the bound on differences of support functions, giving the claimed Hausdorff estimate for compact convex hulls.

The statement is for fixed banks and base prices, with constants allowed to depend on both. It describes optimal hulls, not how many integer covers are near any particular point of F.
