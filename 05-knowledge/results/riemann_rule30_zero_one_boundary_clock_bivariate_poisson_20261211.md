# Rule 30 zero and one time clocks share a Poisson component

The [marked rare-ambiguity process](riemann_rule30_marked_ambiguity_depth_poisson_geometric_20261211.md) comes from runs of zero on one boundary time column. The run of ones on another boundary has exactly the same marginal probability, but the two rare processes are not independent. Here is a direct identity that gives their full shared component, without a new strip computation.

For a fair iid initial row, write B_t(r) for the one-sided coordinate of the t-step Rule 30 light cone ending at r. Let H_b(r) be the length of the initial run of b in B_0(r),B_1(r),…, for b=0,1. Then for every deterministic initial row and w≥1,
```
{H_1(r+2) ≥ w} = {x_(r+2)=1} ∩ {H_0(r) ≥ w−1}.
```
If the column at r+2 is one through time t, its next bit is B_t(r) XOR 1, since the OR sees 1 regardless of the intervening column. This proves the equivalence in both directions, including the vacuous w=1 case. In particular when the initial bit at r+2 is one, H_1(r+2)=H_0(r)+1 (including infinite runs).

## Rare-scale two-color law

Let N2^(−w)→λ. For the joint counts C₀,C₁ of the two colors at depth at least w in an N-site interval, the limit is
```
(C₀,C₁) => (U+V, W+V),
U,V,W independent Poisson(λ/2).
```
In the corresponding spatial point processes the shared events are offset by two lattice sites, which merge only after spatial rescaling. Thus the covariance of the limiting counts is λ/2, while each marginal has mean λ. The total-variation comparison to a bivariate Poisson with parameter N2^(−w)/2 in each component has error O(1/w).

To prove this, begin with the rare zero process at depth w−1, of mean 2N2^(−w), and add the mark x_(r+2). This bit is independent of the whole zero-time history at r, whose inputs lie at or to the left of r. The joint marked Poisson approximation continues to hold with the same O(1/w) bound: cap the depth at excess L=ceil(log₂w), and increase each dependency radius by two to accommodate the mark. The number of mark categories never enters the summed Chen–Stein errors; each site's indicators sum exactly to its zero-run indicator at depth w−1. At extra lags where only marks overlap, the underlying rare events have disjoint cones. Removing the depth cap costs O(1/w) as before. Adjusting the two boundary sites at each end of the shifted sample has probability cost O(2^(−w)).

At each base Poisson point the Bernoulli mark and the geometric excess are independent. A zero clock qualifies at depth w iff its excess is at least one; a one clock qualifies at depth w iff the Bernoulli mark is one. Thus neither, only zero, only one, and both occur with probability 1/4 each. Thinning gives the three displayed Poisson components.

More generally, at depths w+a and w+b with fixed integer a,b, the marginal intensities are λ2^(−a) and λ2^(−b), and the common intensity is λ2^(−1−max(a,b−1)). Indeed both are present at a base zero site exactly when its zero run reaches the larger of these two required zero depths and the extra bit is one. In particular the limiting probability that both maxima stay strictly below their respective thresholds is
```
exp(−λ[2^(−a)+2^(−b)−2^(−1−max(a,b−1))]).
```
This is an exact shared-tail mechanism, analogous to [overlapping prime-bank gap thinnings](https://github.com/eliottcassidy2000/math/blob/65132a289da84d25c370bc31dd9ef2aad4c038e1/05-knowledge/results/ramanujan_erdos930_overlapping_prime_bank_joint_gumbel_20261211.md), but here sharing is forced by the cellular-automaton equation rather than by intersecting prime banks.

The finite deterministic identity was exhaustively checked on all 43,690 input words for horizons 1 through 8. This is a boundary-word result; a run of ones is not the same ambiguity event as a run of zeros, and no statement about the center column or full shield speed is implied.
