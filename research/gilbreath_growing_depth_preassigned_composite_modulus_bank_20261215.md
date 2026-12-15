# Preassigned residue banks on growing-depth Gilbreath prime windows

[Weil's fixed-depth result](https://github.com/eliottcassidy2000/math/blob/09753a2e4fcb9b8dd7fb2e6bef6c7e5442775801/research/weil_gilbreath_prime_windows_joint_coarse_mesh_and_odd_modular_margin_20261215.md) prescribes one large prime modulus. [Euclid's divisor argument](https://github.com/eliottcassidy2000/math/blob/e948d5b852de9847ecb431650d33b5e6e903cbfe/research/gilbreath_common_moduli_for_many_growing_depth_meshes_20261215.md) can choose a modulus after seeing many windows. Here the direction of choice is reversed: prescribe a whole bank **before** selecting the starting prime, and keep almost every start. The bank may use composite moduli and arbitrary marked residues. No assumption about independent or fair fold signs is made.

## Joint statement

Fix β,α,γ with 0<β<α<1 and 0≤γ<α−β. Put L=log X, ℓ=log L, T=L^β. Before inspecting a prime window, choose at most L^γ pairs (q,a) of integer modulus and marked residue with L^α≤q≤2L^α. Repetitions or multiple forbidden residues at one modulus are allowed. For sufficiently small c>0 depending only on the displayed parameters, put D=floor(c√ℓ), H=floor(exp(c√ℓ)). Then a proportion 1−O(1/ℓ) of prime starts in [X,2X] have both:

1. the [growing-depth coarse dyadic-labeled sweep](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md) across H successive gaps, with mesh T;
2. every half-gap fold entry **and every distance between distinct sites in the same row** through depth D at distance greater than 4T from a+qZ for **every preassigned pair**.

Both persist with positive margin after any simultaneous change of the marked prime sites by at most T/2^(D+3). There is no coprimality or primality condition on q; the perturbations are real, not required to preserve primality.

## Endpoint units count the modular slab without a determinant loss

Except for O(1/ℓ) of starts the total span is at most Y=ceil(H L ℓ), by the same sum-of-spans bound used in the growing-depth mesh. Double a half-gap fold entry to get an ordinary integral word in prime offsets. Any actual fold chamber gives the same word evaluated along its fixed sign choices (choose either sign in a tie). At depth t the support occupies at most t+2 prime sites, and the two endpoint coefficients are exactly ±1: the outermost initial gap contributes through a single path and its endpoint appears in no other initial gap in that support. This remains true after converting from gaps to prime coordinates. The coefficients sum to zero. Add the start as a zero-anchored offset if it is not already present. There are k≤D+3 distinct prime sites in the resulting witness; at least one of the two endpoints is not the anchor.

The forbidden half-gap condition puts the doubled entry within 8T of 2a+2qZ. Fix all unanchored offsets except for the nonanchor endpoint. Its coefficient is a unit for *every* modulus, so it is restricted to at most O(T+1) residue classes modulo 2q. In [0,Y], the number of offset tuples for this word and pair is therefore
```
O((T+1)(Y+1)^(k−1)(1/q + 1/(Y+1))).
```
If this estimate exceeds the whole offset box, simply keep the latter. Neither singular coefficients at composite moduli nor the choice of witness position in the window demand an extra factor: the first issue is handled by the endpoint coefficient, the second by ranging over all actual offsets. The number of words from entry cones and the anchor is exp(O((D+1)^2)); for example each cone has at most D(D+1)/2 fold signs, with at most D+1 possible anchor positions in a stencil plus the cases outside it.

## The same bank for all same-row distances

For two distinct sites i<j in a fixed row, the two entry intervals have different left and right endpoints. Their difference still has two outer endpoint coefficients of absolute value one: each belongs to only one of the intervals. Taking an absolute value just permits a choice of two signs when imposing the forbidden residue; it does not change this pivot property. The joint witness now uses at most 2(D+2)+1 prime sites including the anchor, and its two sign cones still contribute exp(O((D+1)^2)) possible words. All subsequent bounds stay in the same stated scales, with an absolute change in the constants in the exponent. The claim does not extend automatically to the difference of two distances whose extreme supports coincide and cancel.

## Put the growing-dimensional sieve on the same bank

The [uniform Bonferroni–CRT tuple bound in the growing-depth proof](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md#a-uniform-sieve-for-every-listed-offset-pattern) applies to every fixed list of k distinct offsets with Y≤L² (also with k≤2(D+2)+1), giving
```
O(X exp(−kℓ+O(k log ℓ)) + X^(1/4)).
```
It is valid regardless of the modulus used to filter the offsets. Relative to the number of starts, and using (Y+1)/L=O(Hℓ), the resulting loss from the bank within the short-span set is at most
```
exp(O((D+1)^2+(D+1)log H+(D+1)log ℓ))
   · Σ_(q,a) min(1, (T+1)(1/q+1/(Y+1)))  + o(1/ℓ).
```
For the CRT error, count all listed offset tuples at most once per word, not once per modulus; their number is X^o(1). In the displayed band q≤Y, the sum is O(exp(−(α−β−γ)ℓ)). Choose c small enough that the combinatorial factor spends less than half that exponential saving. Intersect with the coarse-mesh theorem and the short-span event. Each half-gap changes by at most 2^D times the maximum prime-site displacement, so the strict modular margin remains greater than 3T after perturbations, as does the coarse separation.

This is a preassigned-family estimate, not a claim that an arbitrary entire band of moduli can simultaneously be avoided: the relevant expenditure is the bank's summed density. It still does not control a fixed small modulus, select an entire sign chamber, or reach the prime-2 wall. The adjacent [modular near-tie controls](https://github.com/eliottcassidy2000/math/blob/61c36cda4e46af1f8ddcf57ca5edfddd147ca897/research/gilbreath_local_edge_mesh_support_exponent_20261215.md) concern different read supports; single folded entries are useful here because one endpoint survives with coefficient exactly one.
