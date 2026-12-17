# What the cheapest Mondrian squares remember about the two axes

The [marked critical-layer count](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md) gives the probability of being cheap. This note retains the valuation and both unused pieces of the independent axis budgets **after conditioning on cheapness**. The [expensive-tail rate](https://github.com/eliottcassidy2000/math/blob/0942296d9145cb24992f365ced9d4da710e63e25/research/mondrian-square-ladder-prime-precision-large-deviations.md) and the [exact prescribed-valuation side gaps](https://github.com/eliottcassidy2000/each-problem/blob/d6a61651a1d2e08641629a907259c24692fb2fdf/mondrian/exact-side-gap-with-prescribed-axis-valuations.md) are different questions: here the board is already square and the probability is over the ladder's tile count.

An independent [fixed exact-layer calculation](https://github.com/eliottcassidy2000/math/blob/8877d659841ad1b9a51995456dca54388ec0f925/research/mondrian-square-ladder-marked-valuation-at-the-optimal-layer.md) gives the same odd-floor tie law. The new scope here is the entire cumulative triangle of both slacks, with a total-variation approximation uniform even when the critical window grows.

## The law

Fix p>24. Use the earlier notation: J is digit depth, B is the first axis exponent, V=v_p(n) is the marked extra exponent, and the other exponent is J+V-B. Take h=(J+r)/2 integral, with 0<=r=o(sqrt(J)). On E<=h let U=h-B and W=h-(J+V-B). The triple (V,U,W) lies on V+U+W=r, all nonnegative. Its conditional law, in total variation, tends to the probability bank

    P_r(k,u,w) = p^(-k) / S_r     whenever k+u+w=r,
    S_r = sum_{k=0}^r (r+1-k) p^(-k).

This holds uniformly along any sequence r=o(sqrt(J)), not only fixed r. At the even floor all three marks are zero. At the odd floor the three atoms (V,U,W)=(0,0,1),(0,1,0),(1,0,0) have limiting weights p,p,1. In particular, among the cheapest squares of odd depth, a fraction tending to 1/(2p+1) have a simultaneous tight axis budget and p dividing the tile count. The two asymmetric atoms each have fraction tending to p/(2p+1). At p=31 the nonzero-valuation atom has limiting probability 1/63, not the unconditioned 1/31.

For fixed V=k, the U/W split is asymptotically uniform across the r+1-k allocations, in the comparison bank. The V marginal has a linear penalty r+1-k multiplying the ordinary geometric weight. At r tending to infinity inside the stated window the marginal tends to the ordinary geometric law, so the fixed-floor bias really fades as slack opens.

## Exact count and proof

Let C_l(b) be the integer digit weight of the plus-occupation b in l steps started at plus: multiply each transition probability by p. Put C_l(b)=0 outside valid times and indices. Subtract exact nested suffix tails at k and k+1. The count for (V,B)=(k,b) on the whole block is

    (p-1) [C_(J-k)(b-k) - C_(J-k-1)(b-k-1)].

At the removed endpoint n=p^J subtract one at (V,B)=(J,J); that endpoint never appears in the thin window for large J. This subtraction is a signed exact weight, not an assumption of independence. The table uses a forced plus suffix length k and keeps the named occupation k before removing the valuation prefix.

For any point of the triangle and both remaining lengths l=J-k or J-k-1, the tested occupation is within O(r+1) of l/2. Fourier inversion in the cited marked transfer yields the same local coefficient c_p/sqrt(J) uniformly here. In detail, in the t=O(1/sqrt(l)) window the residual phase due to a displacement o(sqrt(l)) is 1+o(1), uniformly on fixed scaled compact intervals. The top eigenvalue gives Gaussian domination on a centered fixed neighborhood, while the contribution away from it is exponentially small by the strict spectral-radius test. Applying the local limit to both successive tails before subtraction gives

    P(V=k,B=b) = (1-1/p) p^(-k) c_p/sqrt(J) · (1+o(1))

with uniform relative error, since p is fixed and 1-1/p>0. Normalizing proves the total-variation conclusion even while the triangle grows. This also recovers the earlier fixed-r feasibility constant after summing over all triangle sites.

## Cross-topic ledger

* [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinguishes the forced floor, excess digits, and ordering. The exact count above uses the valuation suffix as a forced prefix in the read order, and handles excess by allocating to the two named axes. A single total excess erases which axis is tight.
* [October square-sum port recurrence](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_ports_20261023/README.md) makes path-splice eligibility depend on the named endpoint, not just path counts. Here an ordered slack split similarly identifies which axis could take the next extra exponent. There is no Hamilton-path implication.
* [Fano four-page repair](https://github.com/eliottcassidy2000/math/blob/e0db18b21b4293db86e3eea1a4c86a69b6d22e86/research/fano-heptagon-four-charts-sharp-erasure-recovery.md) supplies a contrasting role for marks: different charts can refer to one physical face, so they must be deduplicated, whereas the two axis slacks are separate even when numerically equal. Do not infer noise-robust observation from the conditional law.
* [Four-zero Gilbreath address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) also distinguishes a final value from a fold address. The independent suffix transition used for the square ladder is absent in actual prime gaps; this does not prove an anchored Gilbreath wall.

## Replay

For each p,J in (3,7),(7,5),(29,3),(31,3), tabulate the two ending signs with initial weights (1,0), stay weight (p+1)/2, and switch weight (p-1)/2. A new plus increments b. Compare the exact difference formula above with the integer loop over odd m in [p^J,p^(J+1)) and both n=m,m+1, using B=sum_(i=1)^J (floor(m/p^i) mod 2) and V=min(J,v_p(n)). This checks all 132 (V,B) cells including zero entries, before endpoint removal. For the small primes this is a check of the abstract digit model only.
