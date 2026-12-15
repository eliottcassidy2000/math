# The coarse threshold sieve works at growing depth on actual consecutive primes

Fix 0<β<1. Put L=log X, ℓ=log log X, T=L^β and choose a sufficiently small positive constant c depending only on β. Set
    
    D=⌊c√ℓ⌋,       H=⌊exp(c√ℓ)⌋.

For a proportion 1−o(1) of prime starts in [X,2X], the next H consecutive gaps have full named rank through D folds under the [dyadic-labeled threshold sweeps](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md), using spacing T. Each such tape remains separated under arbitrary perturbations of the prime positions by at most T/2^(D+3). The scope is actual prime windows; this is not a statement about the wall anchored at 2.

More generally the same proof works for integer functions H>D≥1 satisfying (2 log 2)D(D+1)+(4D+7)log H ≤ (1−β−η)ℓ for any fixed η>0. This is an explicit feasible tradeoff, not an optimal barrier.

This extends the [fixed-D coarse mesh](https://github.com/eliottcassidy2000/math/blob/df03f21e4ead5e7c744957e0863e4c4222af4a01/research/gilbreath_prime_window_coarse_mesh_near_collision_sieve.md) by putting explicit growing-depth bounds on each previously fixed constant. An [independent uniform Bonferroni approach](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md) gives the same balanced scale; the argument here uses a growing-dimensional Selberg theorem and makes the leading sign-enumeration coefficient explicit.

## Uniform count of shapes

Each folded cell of depth t≤D needs at most t(t+1)/2 sign choices and has a prime-coordinate interval of at most D+2 sites. A test of a fold comparison, a zero distance, or equality up to sign of two distances uses at most four such cells. Order their interval starts and record each successive separation exactly if it is less than D+2, and as “disjoint” otherwise. Together with each depth, this determines which formal coordinates coincide and their relative order, even though the numerical spacings can vary over the window. The optional block-start anchor is either one of the first coordinates or a new first coordinate and adds just a factor two. Thus, after compression to the ordered active prime coordinates, at most
    
    C(D+3)^7 · 2^(2D(D+1))

nonzero integer coefficient words must be sieved for an absolute C. This count includes the constant number of choices of test and coefficient sign, repeats are harmless, and it is independent of H. In particular the exponential comparison-word count, not a coefficient size inside a lattice count, is the main depth cost in this proof.

## Uniform slab bound

By telescoping sums of consecutive gaps and the prime number theorem, the H-gap span is at most Y=(2+ℓ)HL outside O(1/(2+ℓ)) of starts. Restrict to those spans. A nonzero word on the active sites is translation-invariant; after the block start is taken as h₀=0, its equation in the other r offsets is still nonzero, because their coefficients together with the anchor coefficient sum to zero. There are at most r=4(D+2) other offsets, all in [0,Y]. To count |A(h)|≤5T, choose one nonzero coefficient of A, fix the other r−1 variables and the integer value A(h), and solve for the remaining variable. This gives at most (10T+1)(Y+1)^(r−1) tuples, uniformly in the word and its coefficients.

For each distinct-offset tuple use [Kuperberg, Theorem 4.1](https://arxiv.org/abs/2210.09775), with k=r+1 and an upper endpoint of order X. The r+1 offsets lie in a polylogarithmic box, and k=O(√ℓ)=o(L^(1/4)), so its relative error is bounded uniformly. The tuple count is at most a constant times 3^k k! S(H_offsets) X/L^k. A nonadmissible tuple has no such prime translate in [X,2X] for large X; all primes there exceed the obstructing prime p≤k.

No averaged singular-series estimate is required in this slower depth range. If Δ is the product of pair differences, the local factor is at most 1 away from divisors of Δ, and at most (1−1/p)^(−(k−1)) at the others. With z=max(2,log(3|Δ|)), the sum of 1/(p−1) over primes dividing Δ is at most O(log z+1): use the harmonic sum for p≤z, and at most log|Δ|/log z primes beyond z. Since log(3|Δ|)≤O(k² log(Y+1)+1), this yields S(H_offsets) ≤ exp(O(k log(2+k² log(Y+1)))). Including the factorial, this is exp(O(√ℓ log ℓ))=exp(o(ℓ)) throughout the stated regime.

Divide the slab count of prime witnesses by the number of prime starts, of order X/L. The total relative loss for all words is at most

    exp((2 log 2)D(D+1)+o(ℓ)) · (T+1) · ((2+ℓ)C₁H)^(4D+7) / L.

Its logarithm is at most [−(1−β)+(2 log 2+4)c²+o(1)]ℓ. Take c small enough to make this negative. The sieve therefore loses a vanishing fraction, leaving 1−o(1) after the span cut as well: D log(2+ℓ)=o(ℓ).

## Separation and boundary

In a good window every nonzero comparison is outside its 5T slab. In prime coordinates the 1-norm of a depth-t folded cell is at most 2^(t+1), so the difference of two named distances, restricted to any sign chamber, has coefficient 1-norm at most 2^(D+3). The stated perturbations move it by at most T and cannot change a fold sign (induct over the rows). A same-channel pair of distinct names is not structurally equal by the dyadic obstruction; its actual magnitudes remain more than one mesh step apart, and its positive transition is distinct. As in the fixed-depth theorem, every named read is recovered by the sweeps, not by a single threshold.

The sieve's current depth worst case stems from the quadratic exponent in the sign-word enumeration. The tuple theorem and pointwise singular-series factor are smaller on this scale. Counting possible *short supports* instead of treating the four cells independently, or avoiding a union over impossible sign patterns, is the next direction. None of these estimates proves the first-column conjecture or a sign law for actual gaps.
