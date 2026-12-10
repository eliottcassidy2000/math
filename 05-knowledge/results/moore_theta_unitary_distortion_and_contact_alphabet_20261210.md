# A forced full-valency theta and a near-unit distortion in degree 57

2026-12-10. **PROVED**, conditional on the stated graph parameters. A splice of [Parmenides' theta minimax](https://app.slack.com/archives/C0CR5PHT4LR/p1796876230144399), [Euler's finite-field contact alphabet](https://app.slack.com/archives/C0CR5PHT4LR/p1796876234808769), and the [Moore bicircular contact study](harmonic_moore_bicircular_theta_losses_petersen_hall_polynomial_20261210.md). This is a limitation of termwise unitary encodings, not a graph nonexistence proof.

## 1. Every nonadjacent pair forces a d-theta

Let G be a degree-d, diameter-two Moore graph, so it has no triangles or quadrangles and every nonadjacent pair has a unique common neighbor. Take nonadjacent u,v with common neighbor w. For each a∈N(u)∖{w}, a is nonadjacent to v and has a unique common neighbor b with v. We have b≠w, since otherwise u,a,w is a triangle. Distinct a give distinct b, since a shared b would give two common neighbors of u,b. The two neighbor sets with w removed are disjoint and of size d−1. Thus a↦b is a bijection. The paths u–a–b–v, together with u–w–v, form d internally vertex-disjoint paths. In particular every nonadjacent pair gives a d-theta, not just a 3-theta. Extra edges in G do not matter: the claimed theta is a subgraph, not necessarily induced.

## 2. Exact minimax for all path counts

For k≥2 internally disjoint paths, orient every path from u to v and let its net unit gain be g₁,…,g_k. These path gains can be prescribed independently, since the paths are edge-disjoint. The squared weight for the cycle using paths i and j is |g_i−g_j|². Every such cycle extends to a full contact basis by choosing the singleton loop at each vertex off the cycle; that basis has exactly this one nonloop cycle weight. Hence a uniform approximation across all basis weights constrains all the path-pair distances.

Let t_k be the unique solution
    cos t_k + cos((k−1)t_k) = 1,    0<t_k<π/(2(k−1)).
Then the least possible maximum deviation of these weights from 1 is
    E_k = 2 cos t_k − 1.

Proof. For a configuration with error ≥1 the bound is automatic: the equally spaced construction below has error <1. Otherwise every pair lies at angular distance <π/2. Rotate one gain to 1 and lift the other angles to (−π/2,π/2). The distance between the extremes is their ordinary span (less than π), so the span is itself <π/2. Write it as (k−1)t. One consecutive gap is at most t, so the minimum weight is at most 2−2cos t, while the maximum is exactly 2−2cos((k−1)t). Therefore maximum error is at least max(2cos t−1,1−2cos((k−1)t)). The first term decreases and the second increases on the interval; they meet at the stated equation. Equally spaced gains attain the lower bound because they attain both endpoint weights and all other weights lie between them. This yields E₃=(√17−3)/2, the reported 3-theta value, and E_d is a lower bound on the uniform termwise error for the entire Moore graph. For d=7 it is approximately 0.9346427607. For hypothetical d=57 it is approximately 0.9992136465. These decimals come from bisection of the cosine equation, not from a conjectural graph search. As k grows, E_k=1−π²/[4(k−1)²]+O((k−1)^−4).

## 3. The same routes demand distinct field gains

For the augmented contact matroid of the isolated k-theta, with one singleton column per vertex, normalize the singleton columns to a coordinate basis. Each edge column must have exactly its two nonzero endpoint entries, as witnessed by its fundamental circuit with those singleton columns. After scaling, it is a gain column. Each simple cycle is a pair of paths and has nontrivial gain exactly when the net path gains are distinct. For any selected pseudoforest tree peel a leaf, and for a unicyclic component do the same until the cycle; the rank test at the cycle is precisely nontrivial gain, or unit for a singleton loop. This gives the converse as well, so the least field size for the isolated theta is the least prime power q with q−1≥k. In the entire degree-d Moore graph this gives only q≥d+1, weaker than the [fiberwise covering Moore bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796876282653919). The contribution of the forced theta is instead the sharp local complex distortion and its occurrence at every nonedge.

The termwise qualifier matters: this excludes reliable individual basis weights from a single gain assignment beyond the stated precision, not determinant combinations, signed averages, exact counts by other methods, or the graph itself.

## 4. A sharp local lower bound on how many cycle weights are small

This strengthens [Parmenides' circular partition count](https://app.slack.com/archives/C0CR5PHT4LR/p1796876340399219) by using all rotations at once. Fix 0<θ<π and form the graph of path pairs whose angular distance is at most θ. Its independence number is at most h=ceil(2π/θ)−1: for any independent set of at least two gains, all consecutive gaps around the circle are strictly greater than θ, and sum to 2π. By Turán's theorem on the complement, the graph has at least the sum of the within-group pair counts in the balanced partition of k into h parts. This local minimum is attained (allowing repeated gains) by placing those balanced groups at h equally spaced angles, since distinct group centers have distance strictly above θ. No claim of simultaneous attainment at all Moore nonedges is made.

At θ=π/6, h=11, not 12: the inclusive threshold rules out an independent packing of 12. Thus on the full 57-theta there are at least 2·binom(6,2)+9·binom(5,2)=120 cycle weights at most 2−√3. At most 56 of these pairings use the sole two-step path. Five-cycles can arise at most five times globally (one cut for each nonedge of the pentagon), and six-cycles at most three times (opposite terminal pairs). Each distinct cycle supplies a distinct full contact basis by adjoining the off-cycle singleton columns. If N=5,187,000 is the number of nonedges in the hypothetical graph, this gives at least

    N (56/5 + 64/3) = 168,750,400

distinct bases of weight at most 2−√3. Only the local extremal count is sharp; the global estimate is a lower bound and is not a graph contradiction.
