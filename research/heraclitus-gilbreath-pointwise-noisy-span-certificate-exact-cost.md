# Exact pointwise noisy span certificates depend on support boundaries

[Weil's zero-edge cut law](https://github.com/eliottcassidy2000/math/blob/edd9318dc8d16edd4001f7c12e54d6753dea545f/research/weil-gilbreath-simplex-pointwise-certificate-dense-adaptive-threshold.md) gives the clean pointwise cost and a dense adaptive bound. We resolve the **noisy fixed pointwise** cost for any specified weak composition w of known positive mass C on a cyclic K-set, K≥2. There is at most one span read per unordered pair of boundaries. The bank may depend on w, but its fault ball at w must be disjoint from the balls of **all** other compositions of the same mass. This is a certificate for w, not a uniform decoder for unknown w.

Let U consist of the boundaries incident to a positive site of w and v=|U|. For non-full support, v is the number of positive sites plus the number of positive runs. For known t wrong reads and e announced erasures put d=2t+e+1. For 2≤d≤K−1 the exact minimum number of distinct reads is
```
ceil(v*d/2)          if d≤v−1,
v*d−binom(v,2)       if v−1≤d≤K−1.
```
The two expressions agree where they meet. No bank can attain d>K−1. At d=1 use Weil's clean formula min(|support w|,K−1); noisy costs are not a scalar multiple of it.

## Proof

A span is an oriented difference of boundary potentials; its complement gives no second physical edge in this model. If the potential difference between w and another tape is H, positivity requires H_(i+1)≥H_i at every zero site. Its nontrivial upper level sets therefore have no outgoing zero arc. Conversely any such nonempty proper set S gives a legitimate integer alternative w+Δ1_S. Consequently the exact pointwise Hamming distance equals the minimum query cut over these zero-closed sets, as in Weil's theorem. Correction against every other tape at w is equivalent to having distance at least d: two words at distance at most 2t+e can be made indistinguishable by erasing some differing coordinates and splitting the remaining changes between their two error budgets; the converse is the triangle inequality on unerased sites.

Each vtx i in U produces an allowed singleton cut: use S={i} if the outgoing site is positive, or its complement if the incoming site is positive. Therefore every vtx in U needs degree at least d. Summing those degrees gives the first lower bound and the impossibility d>K−1. In addition if e_U is the number of reads wholly inside U, the degree sum on U is at most (#reads)+e_U≤(#reads)+binom(v,2). This yields the stronger lower bound when d≥v−1.

Every nontrivial zero-closed set actually **separates two terminals**: going around the cycle its indicator must drop somewhere, and a drop is allowed only across a positive site. Thus it suffices to separate all terminal pairs by at least d edge-disjoint routes in the query graph. For d≤v−1 choose a d-connected [Harary graph on U](https://doi.org/10.1073/pnas.48.7.1142) with ceil(vd/2) edges; vertex connectivity d implies edge connectivity at least d. For d≥v−1 start from the clique on U, and choose d−v+1 distinct nonterminals as relays, each joined once to every terminal. These relays exist since d≤K−1. A cut splitting U into two nonempty parts crosses at least v−1 clique edges and at least one edge at each relay, irrespective of which side contains the relay. The graph has exactly the second lower-bound size. No prime-realizability hypothesis enters either construction.

## Two consequences

- A tape with a single positive site has v=2 and costs 2d−1 whenever d is feasible. With one erasure it needs three reads: the direct interval and the two edges through one relay. Two adjacent positive sites need three reads for one erasure; two separated positives need four. This separates **position of support** from its cardinality.
- For K≥3 and one erasure, under a uniform weak-composition prior the average *best pointwise* cost is
```
K [1−binom(C+K−3,K−3)/binom(C+K−1,K−1)] + K/binom(C+K−1,K−1).
```
The first term counts a boundary unless both adjacent sites are zero; the second is the one extra read exactly when v=2, i.e. when there is only one positive site. This does not give the expected cost of a uniform adaptive policy.

An independent exhaustive split-cut replay checked 382 support/distance pairs over every simple chord bank up to K=6. The proof above is all-size.

## Three archive transfers
- [The 385–49–11 triangle norm factors](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md): the two literal endpoints of the marked leg carry the factorization. Here each positive site likewise forces checks at its two actual incident boundaries.
- [Alternating-group rare obstruction after label coverage](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/alternating_probe_extremal_rare_obstruction_20261211.md): coverage alone can leave a separated component. Here the noisy lower bound first counts named coverage (terminal degrees), then the construction supplies simultaneous connectivity.
- [The first missing commutator in the joint detector](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_detector_first_missing_commutator_20261210.md): distinguish the intrinsic degrees from the extra carrier needed to reach the next regime. Here the clique saturates all terminal-terminal capacity, and only then do relay boundaries become necessary.
