# Pairwise independent Gaussian triples have an exact winner-quota region

The [Gaussian pair extension obstruction](https://github.com/eliottcassidy2000/math/blob/6d4e0ade426ce646f22f330b6e0432b5b9b2ecf2/research/absolute-shtuka-gaussian-pair-extension-obstruction-three-tournament.md) shows that pairwise independent standard Gaussian marginals do not determine the zero-shift winner quotas. In the ordinary one-row three-column maximum model, the **entire** possible quota region is
```
p_1+p_2+p_3=1,     p_j≥1/4 for each j.
```
Equivalently it is the triangle of permutations of (1/2,1/4,1/4). Thus the exact entropy range is [(3/2)log 2, log 3]. This is a joint-law extension calculation for the prescribed pair observations, not a claim about which extensions satisfy other source axioms.

Apply the monotone Gaussian CDF to the three variables, so all three become uniform on [0,1] and every pair stays independent. Condition on the marked coordinate being u. Each of the other two lies below u with conditional probability exactly u, almost surely, by pairwise independence. Their two events need not be conditionally independent. The elementary intersection bound gives
```
max(0,2u−1) ≤ Pr(mark wins | u) ≤ u.
```
Integrate over u to get 1/4≤p_j≤1/2. Ties have probability zero because every pair is independent and continuous, so the probabilities sum to one.

For attainment take U,V independent uniform and W=(U+V) mod 1. All pairs are independent uniform, and W is greater than both U,V when U+V<1 and smaller than both when U+V>1. Hence W wins with probability 1/2, and symmetry gives U,V probability 1/4 each. Apply the inverse Gaussian CDF and permute the marked coordinates to get the three vertices. Mixtures preserve each fixed pair marginal and mix the winner probabilities linearly, so the entire triangle is attained. Shannon entropy is concave, hence reaches its minimum at a vertex and its maximum at the uniform barycenter. All intermediate entropy values occur by continuity along a segment.

This identifies a sharp amount of information missing from the pair reader, even when each observed pair is exactly the independent Gaussian law. No positive-probability ties or changed coordinate weights are used.
