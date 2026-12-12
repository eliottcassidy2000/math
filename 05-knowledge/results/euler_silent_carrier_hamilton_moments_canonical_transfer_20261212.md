# Marked Hamilton moments: exact-count and independently tilted carriers

The [Hamilton-weighted mixture theorem](https://github.com/eliottcassidy2000/math/commit/995d6a832ef2fc543799dd12b472fb220d8327c0) separates competing carriers at a crossover. Here we evaluate the effect of the *exact edit count* on the high moments within one carrier, by reducing it to a single scalar Gaussian penalty.

Fix a bounded vertex-support permutation carrier with nonconstant outside edit row W in 2Z. Assume span 2, valid for the four canonical motifs, and k/N in a compact interior subinterval of the allowed outside means, where N=n−s and s is support size. The internal edit count I is bounded and has the fixed required parity. In the fair tournament, outside rows are independent, and independent of I; comparisons with both vertices outside the support are independent of all edit data. Write Q(z)=E z^W and choose z>0 by zQ'(z)/Q(z)=k/N (mu). Let V be the resulting positive outside row variance. The canonical tournament measure tilts all comparisons by z^(total edit count), so it has independently tilted outside rows, a separately tilted internal table, and unbiased comparisons entirely outside the support. The microcanonical law conditions on exact count k. On that event the canonical and fair conditional laws coincide.

Take ANY compatible tuple P of r named Hamilton paths (repetitions allowed). The event that all occur only prescribes comparisons, and at most 2sr of the prescribed comparisons join the support to an outside vertex: each named path uses at most two incidences at each support vertex. Thus it touches J<=2sr outside edit rows. Expose those rows and the internal comparison table under the canonical conditional law given P. Let W_mark be the sum of their edit counts including the internal count, and set Delta=J*mu−W_mark. The exact transfer is
```
Pr_micro(P)/Pr_canonical(P)
 = E_canonical[ Pr(S_(N−J)=k−W_mark) | P ] / Pr_canonical(total edits=k),
```
where S_b is a sum of b i.i.d. tilted outside rows. Prescribed comparisons entirely outside the carrier do not enter the transfer.

For all r=o(n^(2/3)), uniformly over all compatible tuples, the ratio is
```
(1+o(1)) E_canonical[ sqrt(N/(N−J)) *
                        exp(−Delta²/(2V(N−J))) | P ].
```
Proof: on the same span-2 lattice, Stirling for a binomial, or a scalar exponential tilt and Fourier local limit for the finite row law, gives 2/sqrt(2*pi*b*V) times exp(−Delta²/(2bV)) with relative error o(1) uniformly when |Delta|=o(b^(2/3)). In the tilt proof the higher cumulant error is O(|Delta|³/b²), and the local prefactor changes by 1+O(|Delta|/b). Here Delta=O_s(r+1). The denominator is the same formula with J=0 and a bounded displacement −I, averaged over the internal table. Every exposure is on the correct lattice by the carrier parity. This proves the uniform, relative transfer, rather than an additive error on potentially tiny path tuple probabilities.

**Two consequences.** If r=o(sqrt(n)), the ratio is 1+o(1) uniformly. Summing over tuples gives relative equivalence of the two laws for H^r and the falling factorial (H)_r whenever the moment is nonzero. At r=O(sqrt(n)) the exact Gaussian penalty is the only extra term: the moment is its independently tilted counterpart times the expectation of that penalty under the canonical law biased by the named r-path tuple. One can sample that tuple by weighting every ordered path tuple by its canonical occurrence probability. This compares the moments on their own scale, not just on the ordinary event scale.

For a transposition the remaining row sum is exactly a shifted binomial: w_j indicates whether its two outside comparisons disagree. A marked row is constrained only if both comparisons are prescribed; a row with one prescribed comparison has the same tilted law of w_j as an unqueried row. If J_0 rows have both comparisons prescribed and b_0 of them demand disagreement, the exact factor over the unconditioned fair tuple probability, at r_0=(k−1)/2, is
```
2^J_0 * (r_0)_(b_0) * (n−2−r_0)_(J_0−b_0) / (n−2)_(J_0).
```
This refines the number of read bits to the number of actual double contacts, at most 2r, and puts the marked r-th moment in the hypergeometric polynomial basis of degree at most 2r in r_0. The motif and moment order need not determine which rows actually pay the conditional budget.

This result isolates the difference between exact and tilted high moments. It does not assert a closed asymptotic formula for the independently tilted path-tuple sum or settle Chan–Pak.
