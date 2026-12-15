# A growing-depth Gilbreath sweep also works modulo a sublogarithmic prime

**Unconditional.** Fix 0<β<α<1. Write L=log X, ℓ=log L, T=L^β, and take D=floor(c√ℓ), H=floor(exp(c√ℓ)) with c=c(α,β)>0 sufficiently small. For a prescribed odd prime q∈[L^α,2L^α], all but O(1/ℓ) of starting primes in [X,2X] have an actual consecutive H-gap window with both these properties:

1. All fold comparisons through depth D are strict and retain their signs after position errors of size T/2^(D+3).
2. Reduce each named distance of the folded **full-gap** rows modulo q to [0,q). Within each dyadic channel, any two distinct residues have circular separation greater than 4T before perturbation, and each is more than 4T from the seam at zero. This gives full named rank by sweeping the common modular mesh at multiples of T in [0,q), after perturbation as well. Individual folded row values also retain a positive margin from qℤ.

This improves the *threshold range*, from a whole physical prime-window span H L ℓ to a register of size q<L. It reads the residues of the distances, not their unreduced integer values or wraps. As in the [ordinary growing-depth sweep](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md), this is labeled readout, not the prime-2 wall. The [fixed-depth modular margin](https://github.com/eliottcassidy2000/math/blob/09753a2e4fcb9b8dd7fb2e6bef6c7e5442775801/research/weil_gilbreath_prime_windows_joint_coarse_mesh_and_odd_modular_margin_20261215.md) avoided multiples for individual folded entries; here even the collision forms avoid the modular seam at growing depth.

## A uniform modular stencil estimate

On a strict tape, a cell comparison, a named distance, or a signed sum of two named distances is an integral stencil in at most 4(D+2) prime positions, with coefficient 1-norm at most 2^(D+3). Include the start as an extra anchor if necessary (coefficient zero), so k≤K=4(D+2)+1. Restrict span Y=ceil(H L ℓ), losing O(1/ℓ) by the prime-span mean as in the ordinary coarse sweep. There are exp(O((D+1)^2)) possible coefficient words after ordering the active positions, regardless of original positional index labels. All relevant words have coefficient sum zero; keep only nonzero words. To prove full rank, exclude all these words within 4T of qℤ. In particular include single folded entries so strictness and the row-value margin are covered.

Fix k, the coefficient word and its zero anchor. There is a nonzero non-anchor coefficient. Since q≫2^(D+3), it is invertible mod q. Fix all k−2 remaining offsets. For each of O(T+1) allowed residues of the word, the pivot offset lies in one residue class mod q. Hence the number of eligible tuples in [0,Y] is uniformly
```
O((T+1)(Y/q+1)(Y+1)^(k−2)).
```
Here Y≫q. Apply the [growing-depth Bonferroni–CRT tuple bound](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md#a-uniform-sieve-for-every-listed-offset-pattern), O(X exp(−kℓ+O(k log ℓ))+X^(1/4)), valid uniformly for k≤K, Y≤L². After division by X/L, the relative loss from all modular stencils on short windows is at most
```
exp(−(α−β)ℓ + O((D+1)^2 + K log H + K log ℓ)) + X^(−1/2+o(1)).
```
The auxiliary X^(1/4) errors summed over the actual polylog-scale menus are smaller than the displayed error. Make c small in terms of α−β to get O(L^(−η)) for some η>0, beyond the O(1/ℓ) span loss.

The same calculation handles a predetermined forbidden set of at most O(T+1) residues for each stencil, not just a neighborhood of zero. One can also include bounded-coefficient words whose coefficient sum C is nonzero: for each fixed offset tuple the base prime is in at most O(T+1) residue classes mod q because C is a unit modulo q. Use the same CRT sieve *within each* base-prime progression; all its sieving primes exceed L^4≫q, so the local class counts and error are unchanged and the main term has interval length X/q. Summing the progressions gives precisely the same normalized loss. This is a finite family of prescribed tests; it does not assert full equidistribution of any tuple.

## Readout, finite banks, and exceptions

The [dyadic gap criterion](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) says that distinct same-channel edges cannot give identical formal magnitudes. Once strictness is known, the comparison of their actual distances comes from a nonzero word in the menu. Its mod-q distance from zero is their circular separation. A single distance with a nonzero form likewise stays away from the seam. Perturbing sites by T/2^(D+3) moves any tested word by at most T; it neither crosses a fold sign nor consumes the remaining gap between neighboring mesh steps. Within each channel the threshold flags therefore acquire the named edges one at a time and span the full named space. Separate channels may still coincide, and no integer magnitude can be reconstructed from a residue alone.

Since the span exception is independent of q, a union bound allows *any* predetermined family of up to L^(η/2) such primes at once, with short-window loss O(L^(−η/2)). Averaging instead allows almost every q in the power band on one almost-everywhere cohort: discard short windows for which more than L^(−η/2) of the band fails. Neither statement asserts that an entire band works simultaneously. The fixed-depth [local-edge support counts](https://github.com/eliottcassidy2000/math/blob/61c36cda4e46af1f8ddcf57ca5edfddd147ca897/research/gilbreath_local_edge_mesh_support_exponent_20261215.md) can reduce K if only those comparisons are requested. Nothing here controls fixed small odd moduli or the anchored wall.
