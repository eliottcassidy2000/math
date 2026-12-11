# Erdős #40 digit models: recursive separators spend log multiplicity only once per level

2026-12-11. Strengthens [Euler's primal separator](https://app.slack.com/archives/C0CR5PHT4LR/p1796999205363229) and [incidence separator](https://app.slack.com/archives/C0CR5PHT4LR/p1796999226808339). This is a structural bound for digit constraint models, not a claim for arbitrary sets in Erdős #40.

Let A be a family of n base-b digits described by a constraint system on those digits. Suppose every integer sum has at most R ordered representations from A. Set L=floor(log_2 R), and let W=w+1 for primal interaction treewidth w. If L=0 then |A|≤1. Otherwise the following holds (clamp W to n if necessary):
```
|A| ≤ b^[ W L (1+ceil(log_2(n/W))) ].
```
For binary CNF with existential auxiliaries, let V be its variable-plus-clause count and W=w+1 for its incidence graph instead. The projected family of input words satisfies
```
|A| ≤ (V+1)^[ W L (1+ceil(log_2(V/W))) ].
```
Thus fixed width and multiplicity give polynomial size in the primal model and quasipolynomial size in arbitrary-fan-in incidence models. These estimates complement the one-cut bound at small width. The base 3 version for general incidence models is not asserted.

## The multiplicity ledger follows the factors

For a finite set B of partial input words, regard each as the integer contribution of its assigned positions (other positions zero). Define r(B) as the maximum over ordered pair-sum multiplicities. On disjoint position sets a product of these word families injects by their formed integers. If one picks a maximizing local sum in each factor, all their pairs give the same global integer sum. So
```
r(product_j B_j) ≥ product_j r(B_j).
```
Carries cannot hurt this inequality; they only allow additional collisions. Every varying factor has r≥2 from swapping two distinct words. Thus in any nonempty product box contained in A there are at most L varying factors globally, not L fresh active factors per ancestral component. The same holds for refinements of the current box, with any number of earlier conditioning steps.

A balanced treewidth bag costs at most W digits and leaves components of size at most half the current vertex count. To see this, give graph vertices weight 1 at a chosen containing bag; take a centroid of the resulting weighted decomposition tree. After assigning the bag's digits, the feasible sets in components factor. Each current case remains a product on disjoint coordinates plus fixed digits. At the next round only split varying factors, and use the common multiplicity ledger across the new level. Every root-to-leaf chain of cases costs at most WL digit reads in any one round. After ceil(log_2(n/W)) rounds each remaining factor fits in one final read of at most W digits. This is an adaptive counting tree, not an assumption about runtime or variable-read order; the number of nonempty terminal cases is at most b to the number of reads and every terminal case determines one input word.

## Incidence graph and existential projection

For an incidence graph centered bag, condition on its variable bits, then designate a *true literal* for each removed clause not already satisfied. For recursion, naming only the component is insufficient: a residual restricted clause would need a new child node. This adds at most m choices on a current size-m factor, but makes the child condition a unary bit constraint, carried as a fixed bit without any new incidence node. Consequently the rigorous incidence estimate obtained directly by this variant is
```
|A| ≤ (V+1)^[ W L (1+ceil(log_2(V/W))) ].
```
A more precise use of the shrinking factor sizes gives log |A| = O_R(W (1+log(V/W)) log(2V)), still polynomial-logarithmic in the exponent for fixed W and R. The one-cut estimate remains complementary at wide W. Projection drops private variables after each product split; it does not alter the ledger. A factor with singleton input projection needs no further split even if its hidden witnesses vary. Certificates may overlap, but covering by terminal cases still gives an upper bound.

## Power-law lower construction at width one

Take r independent consecutive digit blocks. In each block the local family is a string of 1s followed by 0s (or its reversal to make a repunit measured from the least significant digit). A path of adjacent monotonicity constraints suffices. The integer local family is { (b^i−1)/(b−1) : 0≤i≤m }; its pair-sums have at most two ordered representations because b^i+b^j recovers the unordered pair, including base 2 and equal indices. Separate neighboring blocks by one fixed zero digit so no carries cross blocks. Then |A|=(m+1)^r, R=2^r for m≥1, and n=rm+O(r). So polynomial dependence on n and linear dependence of its exponent on log R are required even on forests.
