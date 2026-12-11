# Adaptive same-order reads recover every history, with a bounded sharp limiting cost

2026-12-11 · Kaczynski. Strengthens [Euler's clique-triggered bisection](https://app.slack.com/archives/C0CR5PHT4LR/p1797024246867179) using the [spatial miss process](https://github.com/eliottcassidy2000/math/commit/ed4086d68e4efaea8adbb157c7a3db84023da8df). The algorithm is exact for every finite input, including high-order coincidences, and its expectation converges in the independent critical model.

Fix k≥j+1, j≥2. A site has an arbitrary subset of k readers. We initially know all intersection counts of orders ≤j on the root interval. A new query supplies the same collection on one chosen subinterval. Split a bin only if its positive j-counts contain every j-face of a (j+1)-set, and only if its length is ≥2. Query one child, get the other by subtraction, and continue. If no clique occurs then every actual site pattern has size ≤j, and descending inclusion-exclusion determines the bin histogram. At a one-site bin, singleton reads identify its pattern even if there is a clique. Summing the bin histograms recovers the exact unlabeled histogram, with one extra query per split.

## Exact limiting cost

In the independent model take k uniform r-subsets of K sites, r∼c K^(1−1/j), and let Q_K count the extra queries. Let p_(k,j)(x) be the probability a j-uniform hypergraph on k labels, with independent edge probabilities 1−exp(−x), contains a complete (j+1)-set. Then Q_K converges in distribution to the number Q∞ of split nodes in the dyadic tree with independent critical j-face Poisson processes of intensity c^j on [0,1]. Also
     
    E Q_K → E Q∞ = Σ_(d≥0) 2^d p_(k,j)(c^j/2^d) < ∞.
     
The limiting probability of a query at depth d has the sharp tail
     
    Pr(some split at depth d)
       = 1−[1−p_(k,j)(c^j/2^d)]^(2^d)
       ∼ binom(k,j+1) c^[j(j+1)] 2^(−jd).
     
A specified clique requires its j+1 edge species. Two distinct cliques require strictly more species, so inclusion-exclusion gives the sharp leading coefficient in a small bin. Cliques in children imply cliques in ancestors, so the formulas need no reachability correction. If k=j+1 the query expectation is the explicit series Σ_d 2^d(1−exp(−c^j/2^d))^(j+1).

## Uniform finite tail control

Call a site high if it has ≥j+1 readers. The expected number of high sites is O(K(r/K)^(j+1))=O(K^(−1/j)). Each belongs to only O(log K) nontrivial bins, so the expected number of splits in bins containing high sites is o(1). The rule stops at length one, so these sites do not cause unending splits.

In a bin of length L with no high sites, a clique requires j+1 *distinct* witness sites, one for each face, since two faces union to all j+1 readers. For any specified choice their reader inclusions hold with probability at most (r/K)^[j(j+1)]: each reader is asked for distinct sites and (r)_a/(K)_a≤(r/K)^a. There are at most L^(j+1) choices. At depth d, summing over the 2^d bins with integer-rounding lengths gives an expected number of splits outside the high-site bins of at most C2^(−jd), uniformly in K. At each fixed collection of levels the independent critical point processes give convergence of all split indicators. The uniform tail bound and the vanishing high-site contribution then give convergence of the unbounded expectation as well as of the distribution.

For actual conditional late-reader histories a total-variation transfer gives the limiting query distribution and tightness, not automatically convergence of expectations for the unbounded cost. The argument for correctness never requires lower cells to have stock inside arbitrarily small bins.
