# Vanishing polarity bias shifts the mirror-path mean by a finite factor

For an n-pair mirror controller let each independent ordinary sign owned by i have expectation a_i/sqrt(n), where the real a_i are uniformly bounded. Independent seam means are arbitrary in [-1,1]. For the literal count F, uniformly over these arrays and controllers,
```
E F/n! = exp(−L_n)+o(1),   L_n=2 n^(−3) Σ_i binom(d_i,2) a_i².
```
Here d_i are controller outdegrees. For uniform a_i=a, this gives exp(−a²/4) in the regular case and exp(−a²/3) in the transitive case. Seam bias alone does not change the leading mean.

Use the [exact mirror-controller Walsh expansion](https://github.com/eliottcassidy2000/math/blob/a6859cdb14beda02d493c19b71a0e03c61741597/research/chan-pak-mirror-controller-exact-walsh-spectrum.md). For the seam-free degree 2k, a choice of two outgoing edges at an owner is a star. For fixed k, the disjoint stars have total weight (Σ binom(d_i,2)a_i²)^k/k!+O_k(n^(3k−1)) when weighted by the product of owner bias squares. Dropping disjointness gives the ordered power, and each forbidden coincidence identifies at least one of 3k named vertices. Any other admissible supports are also O_k(n^(3k−1)). A disjoint collection has normalized coefficient (−1)^k 2^k/(n)_(2k), with (n)_j the falling factorial, and mean character n^(−k) times its weight. Other coefficients have no larger magnitude. Thus this whole degree contributes (−L_n)^k/k!+O_k(1/n).

A seam level can contain only one seam. At degree 2k there are at most n² binom(n−1,k−1)(n²/2)^(k−1) possible supports, with mean character bounded by (A/sqrt(n))^(2k−1) for A≥1 bounding all |a_i|. Since (n)_(2k)≥(n/e)^(2k), the absolute level contribution is bounded by 2n^(−1/2)(e² A²)^k/(k−1)!, and summing gives O(n^(−1/2)). Similarly the seam-free level has absolute bound (e² A²)^k/k!, by using binom(n,k)(n²/2)^k supports. Thus one may truncate uniformly in the degree and sum the fixed-degree asymptotics, proving the exponential law. This is an expected folded count, not a concentration theorem or a statement about the full path count.
