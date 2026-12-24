# The critical interval pole law is stable below n(log n)^2 edits, and that scale is sharp

For regular tournaments of odd order n, write the nontrivial skew-sign eigenvalues as ±iκ_j, κ_j≥0, excluding the constant direction. Use q_j=(1+κ_j²)/4, the squared absolute nontrivial adjacency eigenvalues, and poles a_j=log q_j/log n. If a regular board is obtained from the cyclic interval tournament by f arc reversals, then for s=1/2+β/log n with β in any fixed compact set the bounded-Lipschitz distance between the two q_j^s-weighted pole measures is at most

    O(min(1, sqrt(f/n)/log n)).

Thus o(n(log n)^2) reversals preserve [the entire critical escort law](https://github.com/eliottcassidy2000/math/commit/0138510d238501d1f47143838b77ccd5a266cf57), not just the two endpoint limits. There are regular boards at Θ(n(log n)^2) reversals where the critical law changes by an atom at zero. This answers the perturbation question after [the independent intermediate pole law](https://github.com/eliottcassidy2000/each-problem/commit/12c6dea6dc1f7ba120967a13101de217ee935cdf).

## Stability

One reversal changes the skew-sign matrix by two entries of magnitude 2, so the squared Frobenius perturbation is 8f. The ordered Hermitian spectra of iK then have squared Euclidean separation at most 8f: expand the trace of the squared difference in the two eigenbases and use the rearrangement bound for the doubly stochastic squared basis overlaps. Pairing positive and negative eigenvalues and applying Cauchy gives Σ_j |κ_j−κ'_j|=O(sqrt(nf)), counting zero pairs as well. The functions of κ≥0
    q(κ)^s,       q(κ)^s g(log(q(κ))/log n)
have uniformly bounded Lipschitz constants for 1-bounded, 1-Lipschitz g, since q≥1/4 and q^(s−1/2) stays bounded up to κ≤n for compact β. Thus each weighted sum changes by O(sqrt(nf)). The original mass is Θ(n log n); dividing and bounding the change of the denominator gives the claim (or the trivial bound if the error ratio is not small). The regularity hypothesis is needed to identify this skew bank with the literal adjacency bank.

## Sharpness by a regular Paley-fiber blowup

Choose odd prime powers b≡3 mod 4 and odd a growing so fast that n=ab and sqrt(b)/log n→γ>0 (for example choose a near exp(sqrt(b)/γ)/b). On n labels laid out in a consecutive cyclic blocks of b, substitute the same regular Paley tournament of order b into every vertex of the a-vertex interval tournament. The resulting graph is regular. Relative to the original n-interval, only the within-block arcs and the cross arcs at block separation (a−1)/2 can differ (or their converse separation (a+1)/2). Hence O(nb)=O(n(log n)^2) edits suffice.

The [regular block spectrum](https://github.com/eliottcassidy2000/each-problem/commit/2ff4d2eec1b111475a4c071e7b262d6456a12e3a) splits into a block-constant part and the sum-zero parts of all b-fibers:
* On the coarse part, the interval skew eigenvalues are multiplied by b. The new q differs from b²q_j^(a) only by subtracting (b²−1)/4. With r=j+1/2, the formula for its square root is b a/(2πr) times 1+O((r/a)²), uniformly; in the far bulk the error term allows a ratio near zero. The mass-weighted difference from replacing this by (n/(2πr))^(2s) is O(n) for compact β: split at r=a/4 and use the relative Taylor bound up to that cutoff and the uniform O(b^(2s)) bounds on each remaining mode. The log pole changes by O(1/log n) on r≤a/4, while the remaining modes have only O(n) mass. As log a/log n→1, the coarse modes retain the same tilted density proportional to exp(βx) on [0,2]. Their total mass divided by n log n tends to (1/(2π))∫₀¹ exp(2βu)du.
* Every nontrivial squared adjacency magnitude in a Paley b-fiber is (b+1)/4, by the usual quadratic Gauss-sum spectrum. There are a(b−1)/2 such paired modes. Their real parts tend to zero and their mass divided by n log n tends to γ/4.

The final law is the nontrivial mixture of that tilted density and the point mass at zero with the two indicated mass rates. At β=0 the atom has weight πγ/(2+πγ). Stability shows that this family cannot have o(n(log n)^2) edit distance from the interval board even after relabeling. Thus the order of the sufficient radius is sharp for arbitrary regular edits. We do not claim the best constant.

The [Plasma clock average](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1084-L1129) converts a family of distinct odd frequency marks into a Parseval bound. Here paired spectral modes give a different quadratic bound on the aggregate edit effect, and the Paley fibers explicitly saturate its scale. No orbit or arithmetic zeta conclusion follows.
