# The all-slot forbidden-star spectrum and the first lost mode

[Euler's two-slot calculation](https://github.com/eliottcassidy2000/math/blob/8ab32a23d949fc13f6857971f22268aee124cb99/research/euler-forbidden-star-two-position-quotient-closed-tree-count.md) extends to any number of forbidden slots, with a tunable weight separating the named and unordered readings.

Let m be the number of ordinary names, k the number of forbidden slots, r=m−k>0. Vertices are injections from the k ordered slots into the m names. A move either replaces a name with an unused name (weight 1), or swaps two recorded slots (weight w≥0). At w=1 this is the simple maximum-marked-swap quotient of the restricted-star chart: the visible ordinary swap is either forbidden/allowed or forbidden/forbidden, and all choices proposing a given replacement give the same quotient edge. We count weighted quotient trees, not all lifted chart trees.

For a partition ν put c(ν)=Σ_(i,j)∈ν(j−i), and let f^ν be its standard-tableau count. The exact Laplacian eigenvalues with multiplicity are

    E(λ,μ) = k r + binom(r,2) − c(λ) + c(μ) + w[binom(k,2)−c(μ)],
    multiplicity f^λ f^μ,

over λ⊢m, μ⊢k with λ/μ a horizontal r-strip. Summing multiplicities of equal E is understood. The weighted tree enumerator is the product of all nonzero eigenvalues divided by m!/r!.

Proof: label positions of permutations, recording the first k and forgetting the order of the last r. On right S_r-invariant functions, the replacement adjacency is C_m−C_k−C_r where C_j is the sum of all transpositions of the indicated positions; the internal swap adjacency is C_k. The commuting left S_m/right S_k module is the restriction of the regular bimodule followed by taking right S_r invariants. The irreducible S_m factor of type λ has right S_k types μ with multiplicity one by the Pieri rule for the trivial right S_r type. The respective central sums act by c(λ), c(μ), and binom(r,2). Subtract adjacency from kr+w binom(k,2). Connectivity already holds for w=0: a spare name lets any two occupied entries be interchanged using three replacements, and replacements change the underlying set. Kirchhoff applies.

## What the unordered read misses

For k≥2 the weighted Laplacian gap is exactly min(m,r+kw), while the gap on functions of just the unordered set of names is m at every w. In the unordered sector μ=(k), the first nontrivial λ=(m−1,1) gives m and all others have no greater content. Outside that sector the content of μ is at most c(k−1,1), so its internal-swap contribution is at least kw. For fixed μ the largest possible content of λ is attained by adding all r boxes to the first row: ordering the added boxes by column, the j-th added column is at most μ₁+j (no common columns, and no additions below the first row past μ₁). Thus the replacement contribution is at least r(k−μ₁) ≥ r. Equality for both bounds occurs at μ=(k−1,1), λ=(m−1,1). The transition is exactly w=1. At w<1 a genuinely slower mode is hidden by the unordered register; at w=1 it ties the observable mode, but contributes its own multiplicity. For k=1 the gap is m.

At w=1 the eigenvalues lose μ but the eigenvectors do not: the multiplicity for λ is f^λ f^{λ/(r)}, by successive single-box branching down to the trivial S_r type. This is why an unlabeled read can recover the first rate yet miss the whole determinant.

## Exact checks

For (m,k)=(4,2), w=1 gives eigenvalues 0¹,4⁶,6²,8³ and 6,291,456 trees, recovering Euler's count. For (m,k)=(4,3), w=1 gives 0¹,4⁹,6⁴,8⁹,12¹ and 22,799,473,113,563,136 trees. At (5,3) the spectrum is 0¹,5¹²,8¹⁵,10¹⁸,12¹⁰,15⁴. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/cb99c84f245e189409f236c7c3f626d460df69c0/research/hadamard-forbidden-star-weighted-young-spectrum.js) verifies 39 graph/weight cases by exact integer trace moments, through twice the number of predicted distinct eigenvalues. The squared predicted annihilator has trace zero using these moments, so no hidden eigenvalue can lie outside the proposed list; the earlier moments fix the multiplicities. This concerns abstract repair charts only, not prime adjacency.
