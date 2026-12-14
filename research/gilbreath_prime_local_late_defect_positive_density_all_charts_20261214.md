# Most actual prime columns have a nearby late defect in every four-row chart

Combine [the local late-defect moat](https://github.com/eliottcassidy2000/math/blob/80613168d45c6ad32e1c1ce2b52ceb75856f245e/research/gilbreath_local_late_resonance_defect_moat_and_density_20261214.md) and [the positive-density depth-two proof](https://github.com/eliottcassidy2000/math/blob/87ad3017bce9577fb0a42ef372d3536297b17fa4/research/gilbreath_actual_prime_curvature_positive_density_two_rows_20261214.md). The local moat charged each positive integer cell at threshold 1. Actual prime heights permit a threshold of order log X on a large joint set of columns. This improves the late-defect lower bound from L/log X to L, and gives the same bounded radius simultaneously for every reference chart at most locations.

## Fixed-depth large cells on a jointly marked set

Fix a starting depth h, ε,c_0>0 and δ∈(0,1). Take an actual prime interval (x,x+H], X≤x≤2X and X^ε≤H≤X, containing a block of L≥c_0 H/log X consecutive half-gaps. For each fixed d>=1, the number of depth-d cells in an integer height interval of size Y+1 is
```
≪_(d,ε) (H/log X) [T^(−1)+T^d (Y+1)/log X],   T≥1.
```
For our application T is fixed and Y=O(log X). Proof: cap top gaps at B=ceil(T log X), discarding O_d(H/B) cones. After keeping a free common gap shift u, fix d−1 other shape coordinates. Each prescribed apex determines the final shape coordinate up to O_d(1) choices: freeze the sign chart (d fixed) and use its newest-gap coefficient ±1, or invert the d successive two-branch absolute values. Hence O_d(B^(d−1)(Y+1)) shapes. The fixed-dimensional sieve for the d+2 prime labels costs O_(d,ε)(H/(log X)^(d+2)) per singular weight. Average that weight over u at cost O_d(B): each positive pair difference is affine injective in u and O_d(B), so Hölder and fixed moments of the divisor weight suffice, exactly as in the depth-two argument. This establishes the bound.

Consequently first choosing T large and then η>0 small, for all four fixed d=h+1,…,h+4 the union of columns with any of those heights below η log X occupies at most δL/3. Unknown comparison signs do not enter this sieve. Any bounded number of interval-edge cells may be discarded.

## Bounded moat, uniformly over phase charts at those same centers

A trial chart assigns a constant or alternating reference sign to each of the next four comparison rows (including an independent choice of overall sign in each row). Some prefix r≤4 has two resonances, by the five cumulative phase bits. A defect in that prefix is called late if it occurs at or after the penultimate resonance. For every interior center i, place an input window of radius R=4(q−1)+4 in the row h, for an integer q chosen below. The total row-h height mass is O_h(H) (each height is bounded by the sum of its h+1 top inputs). Thus these windows have total mass O_h(q H), and outside at most δL/3 exceptional centers their mass is at most C_(h,c_0,δ) q log X. This is one mass mark shared by all the charts and all their eligible prefixes, not a separately optimized reference bound.

If such a chart has no late defect in the window, the deterministic localized resonance identity bounds the chosen terminal height by C_r/q² times that input mass. Choose q, depending only on h,ε,c_0,δ, so large that the result is <η log X. At the jointly marked large-height centers this is impossible. Hence **at least (1−δ)L interior centers** (for sufficiently large X) have the following single property: *for every four-row reference chart, some prefix with two resonances has a late defect within distance R*. There is no union loss over the number of reference choices: the same high-output and local-input tests exclude them all. Fixing one chart, a single late defect covers at most 2R+1 centers, yielding Ω_(h,ε,c_0,δ)(L) late defects for that chart, and in fact for a single selected prefix per chart. Ties are immaterial. This is a spatial moat for most centers, not yet an estimate at one nominated prime-2 wall site.

## Weighted deterministic variant with more resonances

For any r fixed, reserve m>=2 of its resonances and mark a defect late if it occurs at or after the m-th last resonance. In the local coarse product, every remaining error now has at least m later resonances and its output position carries a factor q^(−m) rather than q^(−2). Thus a terminal cell of height at least Z>0 away from late errors requires local input mass ≫_r Z q^m. Summing window membership and charging endpoint/defect neighborhoods gives
```
P_Z ≪_r U/(Z q^(m−1)) + q(D+1)
P_Z^m ≪_r (U/Z)(D+1)^(m−1),
```
where P_Z counts terminal heights at least Z, U is total input mass, and D is the late-defect count. For the second assertion optimize q, choosing the nearest integer >=1; if the optimizer is below 1 use directly P_Z≤2^r U/Z. This recovers the previous positive-cell inequality at m=2,Z=1 and isolates which late rows absorb the height-scale penalty. Constants depend on the fixed strip depth; there is no uniform growing-depth conclusion.

Three archive routes: [newest-gap inverse at growing depth](https://github.com/eliottcassidy2000/math/commit/fc6e82214b3a551cc9d66575a052f8e9247839a3), [squared-energy localization](https://github.com/eliottcassidy2000/math/blob/2aaf5998d70ebbdb2e62dcd172d50d1a34373a03/research/gilbreath_fold_squared_pair_energy_exact_sparse_tomography_20261214.md), and [odd modulus sign strata](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/research/gilbreath_odd_prime_row_curvature_period_veto_20261214.md). They respectively supply a single pivot without chart proliferation, suggest a thresholded mass read, and distinguish reference phases from the physical signs of the tape.
