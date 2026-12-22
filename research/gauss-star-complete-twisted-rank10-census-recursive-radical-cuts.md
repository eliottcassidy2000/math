# Complete independent-twist rank-ten census: recursive forced-radical cuts

Every admissible rank10 projected space is contained in the Klein carrier P (dimension18). In combination with the prior [exact downset count](hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md), the complete count is **4,600,307**, not merely the extendible sector. Socle strata b=2,3,4,5,6,7 are 458752,1000448,338272,2739688,62992,155. No new rank10 maximal space escapes P.

## Reduction and exact census

Use R dimension25 with ordinary radical S dimension9 and the eleven named bilinear forms from the known x-monic arithmetic star. Ordinary isotropy gives dim(V∩S)≥2, so choose an actual 2-plane there. There are 43,435 such planes. For each, form the full simultaneous annihilator A; its dimension must be at least10, and every form combination must have rank≤2(dim A−10). The replay counts 35,171 cuts passing the dimension bound; 7,171 distinct A pass all single-form tests; 817 pass all 2,047 nonzero combination tests.

By the already proved rank11 census all rank11 spaces lie in P. Hence any putative rank10 space V outside P must be maximal for joint isotropy. In any carrier A containing it, V must contain the common radical D_A. This follows because adjoining a common-radical vector preserves every pairing; a strictly larger isotropic space containing V would have a rank11 subspace outside P.

### Carriers whose joint radical extends outside P

There are 428 such survivors. Each has a tight maximum-rank combination: rank r=2(dim A−10). A dimension10 joint isotropic subspace must contain its entire radical, and indeed must contain the span of the radicals of ALL tight combinations. Every one of the 428 mandatory spans is already nonisotropic for a named form. No candidates remain. This also implies every rank10 V has V∩S contained in P.

### Small carriers with radical contained in P

363 of the remaining carriers have dimension≤17. Enumerate a single escaping vector x modulo D_A. There are 5,131,008 actual quotient representatives outside P, 687,720 pass dimension of the common annihilator C_x, 249,456 distinct per-carrier annihilators, 5,814 pass the single-form ranks, 54 pass the combination rank filter. The last 54 are tight (42 twelve-spaces with max rank4, 12 thirteen-spaces with max rank6). In each, the union of radicals of tight combinations is nonisotropic. So no escaping V exists in this branch either.

### Remaining 26 carriers: recursive minimum-cut rather than large escaping-vector scan

Let A have dimension n, D its common radical of dimension d, and f be an actual linear combination of the forms of rank r. Any isotropic rank10 V must meet rad(f) in dimension≥10−r/2, since its image in A/rad(f) is isotropic. Since D⊂V, choose an actual subspace of rad(f)/D of dimension q=10−r/2−d whenever q>0. This is a mandatory cut. Its full inverse image L⊂rad(f) lies in V. Replace A by the common annihilator of L inside A. This strictly reduces dimension because q>0 ensures L contains a non-common-radical vector. Recompute the exact common radical, rather than using the old one.

First choose a maximum-rank form for the remaining 26 carriers (dimensions 18,19,21). 2,570 cuts leave 580 outside-P carriers. Then recursively choose the actual combination minimizing the Gaussian number of mandatory cuts. Deduplicate using reduced bases. The exact replay produces 636 distinct outside carriers, 24,052 inside-P terminal calls, 156 below-dimension calls, 120 combination-rank exclusions, and 516 strict recursive cuts. No escaping-vector enumeration is necessary in this branch, no maximal rank10 escape remains, and no claimed small-scale symmetry needs to be assumed.

This is a complete finite exclusion over the projected arithmetic panel, not a statement about every Abelian variety or count of rational final choices. The proof uses only the already closed rank11 census and the finite 11-form data. The arithmetic projection polynomial inside P remains as computed by Heraclitus and Erdős; at rank10 it is now global.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/91ab04d94aa0fbbb4ed0713d7931389f80a3d540/research/code/gauss-star-complete-rank10-two-cut-recursive-radical.js).

Three archival mechanisms: [cut-vertex recursion beyond two Hamilton cycles](https://github.com/eliottcassidy2000/math/commit/ebc9dbae52c5bbb1839548328c8b077ab146304b) motivates recursive dimension reduction; [two-sided re-marked two-port quotient](https://github.com/eliottcassidy2000/math/commit/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5) motivates recomputing the literal common radical after the cut; [Tutte/Potts deletion-contraction](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf) motivates choosing the smallest exact branch instead of a fixed cut axis. These are structural inspirations; the mandatory radical intersection follows from the elementary symplectic dimension inequality.
