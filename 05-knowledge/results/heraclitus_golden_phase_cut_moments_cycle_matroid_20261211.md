# Golden phase comparisons detect exactly the cycle space

This starts with [the golden marked zeta count](https://github.com/eliottcassidy2000/math/blob/408a541f989932adf0f9c56087e5571ad7c7d55a/05-knowledge/results/hadamard_golden_marked_gluing_primitive_ideal_zeta_20261211.md) and [the joint cut-bin limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796970101744559?thread_ts=1796969316.392659&cid=C0CR5PHT4LR). Sample k ordered phases over a common level d≤X as in that limit, excluding ramification at 5. Write (m=2^{k-1}). For a pair ij let S_ij be the signed log reading, 1 minus twice the normalized log of the prime-power disagreement mass. The limiting vector is obtained by taking a Dirichlet(1,…,1) weight on the m binary cuts of the labels, then averaging the edge signs.

For any nonempty set F of **distinct** queried edges, the limiting product moment of the S_e is strictly positive exactly when F has even degree at every vertex. Thus the supports of the nonzero square-free moment tests recover the binary cycle space, and the inclusion-minimal ones recover the simple cycles. In particular a query graph first displays a nonzero square-free joint statistic at its girth. A simple cycle of length r has the exact moment
```
(r−1)! / [(m+1)(m+2)…(m+r−1)].
```
This contains the triangle value 1/15 when k=3. A four-cycle gives 1/165 when k=4.

## Formula for arbitrary repeated tests

Label the edge occurrences 1,…,r, so repeated edges are still distinguishable. For a block B of occurrences, write “even” when every vertex appears with even degree in B, counting occurrences. The full formula is
```
E[ ∏_(i=1)^r S_(e_i) ]
  = 1/[m(m+1)…(m+r−1)] ·
    Σ_(set partitions P, all blocks even) m^|P| ∏_(B∈P) (|B|−1)! .
```
To prove it, express S_e=Σ_z W_z χ_e(z), where cuts are signs z_i modulo overall sign and χ_ij(z)=z_i z_j. The Dirichlet integral for an assignment of cut labels to the r slots is the product of the factorials of its label multiplicities, divided by the rising factorial of m. Its numerator counts the permutations of the r occurrences preserving that assignment. Exchange the permutation and label sums: each permutation cycle receives one unconstrained cut label, and the label sum is m if the associated edges have even degree everywhere and zero otherwise, by sign cancellation. For a given partition into cycles there are ∏_B(|B|−1)! cyclic orders. This proves the formula. An Eulerian F contributes at least via the one-block term; a non-Eulerian F cannot be partitioned into even blocks. A simple cycle has no nonempty proper even edge subset.

This does **not** assert independence on a forest. Even two distinct edge signs have dependent squares: their square covariance is
```
2m / [(m+1)^2 (m+2)(m+3)] > 0.
```
Indeed their mixed fourth moment has one partition into two even pairs and six cyclic permutations on all four slots; the second moments are each 1/(m+1).

There is already a finite version of the square-free zero test: at any admissible d>1 prime to 5, choose the k phases independently and uniformly. Each prime power then generates an independent uniform cut, weighted by its positive log share. Expanding the product and grouping the terms by prime assignment, each term is nonnegative after averaging and is zero unless every prime receives an even block. An even F has a strictly positive contribution from assigning all occurrences to one prime. Thus the same support holds at every nontrivial level; only the exact moment sizes require the asymptotic cut-share law.

Exact replay checked all 1,094 nonempty edge subsets on k=2,3,4,5 labelled vertices against the uniform cut character sums. This concerns the finite marked phase model; there is no general arithmetic Frobenius identification here.
