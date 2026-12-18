# The residual quadratic covariance law is continuous and singular, with an exact edge tail

The [residual covariance sign law](https://github.com/eliottcassidy2000/math/blob/53c533d02614b5d957c0cafe8cd3ad522bfc4990/research/heraclitus-narcissistic-quadratic-residual-covariance-signs.md) is atomless. The [moving-window refinement](https://github.com/eliottcassidy2000/math/blob/f6dce3459f14541783336ace95b5fb5aa3d7e164/research/narcissistic-quadratic-residual-quantitative-tie-band.md) bounds mass in arbitrary short intervals. Its CRT law has a complementary property: **it gives full mass to a set of Hausdorff dimension zero even though its support is a finite union of nondegenerate closed intervals.** At its lower edge we can also give an exact small-window asymptotic. These statements persist on fixing any finite set of local residues, including the 13- and 17-phases.

Normalize by subtracting the least possible log product, putting the lower edge at 0. Over the unfixed split primes p≥13, the independent increment X_p is zero with probability 1−5/p, and its three positive values lie between c/p³ and C/p³. This follows from the logarithm of the ratio between W_p=6,4,1 and W_p=0, of probabilities 1/p,2/p,2/p respectively. Set X=ΣX_p. Use [Williams's Mertens theorem in arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), which gives ∑_(p≤y,p≡1 mod 4)1/p=(1/2)log log y+constant+o(1). Finite deletions only alter the constant.

## Exact lower-edge mass

Let
```
B = lim_(y→∞) (log y)^(5/2) product_(p≤y, unfixed split) (1−5/p).
```
This limit is positive and finite by the reciprocal-sum asymptotic and the absolute convergence of the quadratic error in the logarithm. Then
```
P(X≤δ) ∼ 3^(5/2) B / (log(1/δ))^(5/2)       (δ↓0).
```
Indeed, if X≤δ, every prime below a fixed sufficiently small multiple of δ^(−1/3) must take the zero increment. Conversely, set all primes through y=δ^(−1/3)(log(1/δ))² to zero. The independent remaining sum has expectation O(Σ_(n>y)n^−4)=O(y^−3)=o(δ); by Markov it falls below δ with conditional probability 1−o(1). Both cutoffs have log y∼(1/3)log(1/δ), giving the same constant. The density of sieve lag values in such a fixed band agrees with this probability by the CRT weak limit and absence of atoms. This is an edge law, not a claim of sharp anti-concentration near every interior threshold.

## Why the law is singular

For a fixed integer A>1 use y_j=exp(exp(j²)), z_j=y_j^A, ignoring finitely many initial j so that their windows are disjoint. Put T(v)=Σ_(p≤v,X_p>0) log p. Chebyshev's prime bound by partial summation gives E T(v)=5Σ_(p≤v)(log p)/p=O(log v). Therefore T(z_(j−1))≤log y_j eventually almost surely: the Markov bounds are summable. On the independent blocks (z_(j−1),y_j], the event of adding at most K log y_j to T has probability ≥1/2, for a sufficiently large fixed K independent of A. On the disjoint block (y_j,z_j], the probability of all zero increments tends to A^(−5/2), by the product asymptotic. These two favorable events together occur infinitely often almost surely by independence between j-blocks.

At any such j, the actually selected finite configuration through z_j has probability at least y_j^(−K−2) for large j. The nonzero-coordinate logarithmic surprisal is at most T(z_j)≤(K+1)log y_j, because each nonzero symbol has probability ≥1/p. The zero-coordinate surprisal is O(log log z_j)=o(log y_j). Thus at most y_j^(K+2) such configurations need be covered. Each determines X up to the deterministic tail bound O(z_j^−2). For every s>(K+2)/(2A), the sum over j of the s-powers of those covering diameters is finite. The limsup of these covers has full measure and Hausdorff dimension at most (K+2)/(2A). Intersect over integer A to get one full-measure set of Hausdorff dimension zero. Together with atomlessness this is singular continuity, not an atomic law.

## Why the support nevertheless contains full intervals

Let a_p be the largest increment; it is comparable to p^−3. For large p,
```
sum_(q>p, unfixed split) a_q
  ≥ c p^(−5/2) sum_(p<q≤p^(5/4), unfixed split) 1/q
  ≫ p^(−5/2) > a_p.
```
The reciprocal sum tends to (1/2)log(5/4)>0 by the same Mertens theorem. Hence in a sufficiently late tail even the binary choices 0,a_p fill the entire interval from zero to the total tail maximum. To see this, the two intervals coming from a choice at p and the remaining tail overlap, so recursively keep a remainder between zero and the subsequent tail sum, which tends to zero. The full four-choice tail fits in the same interval and cannot enlarge it. All finite prefixes have positive cylinder mass and uniform tails, so every tail choice lies in the topological support. The finitely many initial coordinates just translate a finite union of such intervals.

This distinguishes the set of possible sieve corrections from the set which carries nearly all their lag-frequency mass. Neither statement estimates simultaneous quadratic prime values or proves Hardy–Littlewood.
