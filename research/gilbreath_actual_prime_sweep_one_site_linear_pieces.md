# A one-site sweep replaces the quadratic-depth sign-word bill

**Unconditional, actual consecutive-prime windows.** The [uniform growing-depth sieve](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md) counted signed coefficient words. Here we instead fix all but one marked prime site and count affine pieces of the *actual* absolute-difference computation, without enumerating any sign-chamber words. This removes the O(D²) term in its exponent.

Set L=log X, ℓ=log L, T=L^β for fixed 0<β<1. Let D≥1, H≥D+2, Y=⌈HLℓ⌉≤L². Put K=4(D+2)+1 for the full labeled distance bank. The fraction of exceptions among consecutive-prime starts in [X,2X] is at most
```
 O(1/ℓ) + exp(−(1−β)ℓ + (K−2)log H + O(K log ℓ + D)) + o(1)
```
uniformly for D=O(ℓ), within the stated span range. In the useful regime the exponential term decays. The bank separates every two distinct named distances in the same dyadic channel by >4T and all intermediate adjacent sign comparisons are >4T from zero. As before, the mesh of spacing T is stable under arbitrary perturbations of the prime sites by T/2^(D+3) and has full named rank.

In particular for sufficiently small c_β>0 one can use D=⌊c_β ℓ/log ℓ⌋ and H=⌊ℓ⌋ on almost every start. More generally for any fixed 0<α<1 one can combine D≈c_βℓ^α with H≈exp(c_βℓ^(1−α)) by choosing the constants small. This is a real depth-width gain over having both parameters tied to the square-root scale; it still does not pick a sign chamber or anchor the trajectory at 2.

## Keep the fold rule, remove the word enumeration

A row-d cell is a function of its full consecutive interval of d+2 prime sites (row zero is the prime-gap row). Each bad test involves at most four such intervals. For a distance near zero take its signed difference before the final absolute value. For two distances near equality take one of the two signed sums/differences of their pre-absolute differences. For strictness at an intermediate fold use the signed difference of the adjacent children. These are functions, not a fixed choice of all signed coefficient lists.

There are only polynomially many *abstract interval templates* in D: record the at most four depths, the order of the interval starts, and their consecutive rank gaps truncated to D+2, identifying all larger gaps as one disjointness case. When consecutive interval starts have gap at least D+2 the earlier interval cannot overlap any later one across that gap; the intervening unmarked ranks are immaterial. For a range of allowed edge lengths, dropping rank restrictions not needed for overlap only enlarges the union bound. Specifying which of the at most K sites is the anchor (either the first occupied rank or an extra site of shift zero) also costs only a polynomial in D. In each fixed template, all prime labels in the union are ordered distinct variables; the recipes for the row cells refer to their original ordered intervals, so no assumption about equal numerical spacing is made.

At an actual strict input, a nonzero formal test has some non-anchor site with nonzero coefficient, since the sum of all coefficients in prime-position coordinates is zero. For a strictness failure take the first row with a zero adjacent comparison: its input cells are affine in a neighborhood because all earlier folds are strict, and the adjacent difference has nonzero coefficient at an extreme site. For distance tests once strictness holds, the signed form is nonzero when comparing distinct edges within one dyadic channel, by the [dyadic collision classification](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md). A single named distance also has nonzero extreme coefficient. Thus we may insist that the chosen free non-anchor site is on an affine piece of **nonzero slope** of the relevant test. This restriction is what prevents counting a whole zero-slope interval as a near equality.

Now freeze all the other prime sites. Each initial gap is an affine function of the free site. If two functions have P and Q affine pieces on the line, the absolute value of their difference has at most 2(P+Q−1): refine at their combined breakpoints, then split at most once per affine interval. So a row-d cell has at most 4^d pieces, regardless of which one site varies or the chosen other values. A signed combination of four cells has at most 4·4^D pieces. On each piece of nonzero slope, that slope is a nonzero integer (we use full gaps); a slab of magnitude ≤4T allows O(T+1) integer choices. At the actual input a local affine interval exists by the preceding strictness/minimal-failure argument, so it is counted even if a different portion of the univariate function is flat.

Choose the other k−2 offsets in [0,Y], the free-site label in at most K ways, and keep the anchor fixed. The count of candidate offset patterns for a given k, summed over templates, is
```
 exp(O(D+1)) · (T+1) · (Y+1)^(k−2).
```
Order and distinctness restrictions can only reduce the count; every pattern counted by the sieve uses distinct labels. We deliberately retain *all* sites in the template, including ones whose linear coefficient vanishes at this particular input. All are prime in an actual witness. That is preferable to enumerating coefficient supports.

## The same uniform sieve pays the new bill

Use the same [uniform elementary Bonferroni bound](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md#a-uniform-sieve-for-every-listed-offset-pattern). For each list of k distinct offsets, it gives
```
 O(X exp(−kℓ+O(k log ℓ)) + X^(1/4)).
```
All its estimates remain uniform at K=O(ℓ): the cutoff z=L⁴ dominates pair-collision loss, the Bonferroni order is O(Kℓ), the reciprocal-prime loss is O(log ℓ), and the CRT error is X^(1/4) independently of the template. Divide by X/L and substitute Y≈HLℓ. The main relative loss is exp(−(1−β)ℓ+(K−2)log H+O(K log ℓ+D)); the total number of patterns multiplying the X^(1/4) error is X^o(1) in the stated range. The discarded fraction with larger span is O(1/ℓ) by the original sum-of-spans bound. The coefficient norm bound of the strict test on its local full chamber is ≤2^(D+3) at every site; its sign remains fixed under the stated perturbation by continuity up to the first sign change. The chosen mesh then reads each edge once per channel with no accidental merger.

The same proof works for [Cauchy's bounded-range bank](https://github.com/eliottcassidy2000/math/blob/61c36cda4e46af1f8ddcf57ca5edfddd147ca897/research/gilbreath_local_edge_mesh_support_exponent_20261215.md), with K replaced by 2min(D+q+2,2(D+2))+1 for named edge length ≤q. For the bank of local turn tests alone K=D+5. These are genuine savings on the width term; neither bank automatically substitutes for the whole named distance bank.

**Boundary:** this improves generic readout at growing locations and grows the depth unconditionally. It supplies no global gap law, no density of specified sign chambers, and no assertion about the left wall starting at the fixed prime 2.

## A preassigned growing prime modulus fits the same larger depth

This also improves the depth scale in [Weil’s preassigned modular sweep](https://github.com/eliottcassidy2000/math/blob/30a35433fb2e93ae1ecb6e5342d300476f7ee755/research/weil_gilbreath_growing_depth_modular_sweep_and_affine_stencil_margin.md). Fix β<α<1 and any prescribed odd prime q≍L^α. Restrict to 2^(D+3)<q, automatic at the new displayed depth and also at depths ℓ^a for a<1. On any active one-variable affine piece, the slope is a nonzero integer bounded by 2^(D+3), so it is invertible mod q. In each block of q consecutive input integers, the condition that the test be within 4T of qℤ selects only O(T+1) residues. Summing over the disjoint affine pieces, including their incomplete blocks, gives
```
 O((T+1)(Y/q+4^D))
```
eligible values of the free site. Keep all real strictness tests and impose modular zero and pair-distance tests as in the cited sweep. The same templates and tuple bound now give an exceptional fraction at most O(1/ℓ)+o(1) plus
```
 exp(−(α−β)ℓ + (K−1)log H + O(K log ℓ + D)).
```
For the Y/q part use Y≤O(HLℓ); the 4^D part is actually paid from the larger exponent margin 1−β. Thus smaller c depending on α−β permits the same D proportional to ℓ/log ℓ and H=⌊ℓ⌋, or the stated longer width with a smaller power of depth. Modular separation is circular and the real sign tests again protect the fold computation. Residues within each channel remain distinct at mesh T on [0,q) under the same perturbations, including avoidance of a wrap through zero. No wrap count or fixed small q follows, and the modulus need not be selected after looking at the input.

For individual folded entries and individual same-row distances, this also transfers [Erdős’s preassigned composite modulus bank](https://github.com/eliottcassidy2000/math/blob/46634bdaf0b57a087d81adb8db68bb1676a2583e/research/gilbreath_growing_depth_preassigned_composite_modulus_bank_20261215.md) to the new depth scale. Choose the unique outermost prime of the entry or distance. Its slope is ±1 wherever the corresponding folds are strict. If this is the anchor, use the opposite extreme, also unique. Consequently the full-block residue bound is valid for any modulus, not only for primes. A bank of at most L^γ forbidden classes at moduli ≍L^α multiplies the estimate by at most L^γ, so it has decay when β+γ<α<1 with the same smaller depth constants. This argument does not give arbitrary *two-distance comparison* modulo a composite modulus, where the freely chosen slope need not be invertible.
