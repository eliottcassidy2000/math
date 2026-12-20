# Exact adaptive and fixed noisy read budgets for even lane masks

[Balanced rank/residue panels on consecutive primes](erdos-gilbreath-balanced-two-panel-rank-residue-saturation.md) realize all even eight-bit masks in each marked class, but no singleton. The zero-test budgets with rereads therefore differ from the [singleton-fiber budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/a25058f3dd87dc7b93adab9fc7798762eb52149b/abstract-concepts/gilbreath-noisy-rank-marked-lane-zero-test.md). The replacement is the complete graph of weight-two witnesses.

Let n≥2 and put
```
C_n(K) = n*(K/2)                       when K is even,
       = n*((K−1)/2) + n−1             when K is odd.
```
In any family contained in the even code and containing zero and all weight-two words, the following worst-case costs to distinguish zero from nonzero are exact for t wrong answers and e flagged erasures (each erasure costs one query). Named lanes may be reread.
```
adaptive: C_n(t+1) + t + e
fixed:    C_n(2t+e+1).
```

In particular with one wrong answer and no erasure the eight-lane balanced prime fibers need **9 adaptive or 15 fixed reads**, not the 17/24 for eight independent singleton witnesses. With two wrong answers they need 17/23. This is a finite prime-window read result, not an Euler-tour-conditioned claim or a proof of Gilbreath.

## Proof

For nonnegative integer counts b_i, the minimum total subject to b_i+b_j≥K on every pair is C_n(K). To see it, if b_min≥ceil(K/2) the total is at least n ceil(K/2). Otherwise every other coordinate is at least K−b_min; minimizing the resulting total places b_min at floor(K/2). For odd K use one floor and n−1 ceilings; for even K use all equal.

**Fixed.** A pair word differs from zero on exactly the queries made to its two coordinates. If their count is at most 2t+e, erase up to e of those distinguishing answers, and split the remaining positions into two groups of at most t to form a common transcript. Conversely every even nonzero word contains a pair. If every pair contributes at least 2t+e+1 queries, zero and any such word still differ on more than 2t nonerased positions. This proves both directions.

**Adaptive upper bound.** Fix quotas b_i attaining C_n(t+1). Query each lane until it has produced its quota of *zero* answers, stopping earlier if t+1 ones have been seen in aggregate. The latter certifies nonzero. If the quotas have all been met, any compatible word containing a pair of ones would already require at least t+1 lies, so the true word is zero. Before termination there are at most C_n(t+1)−1 zero answers, at most t one answers and at most e erasures. This proves the claimed cap.

**Adaptive lower bound.** The adversary first submits e erasures. On a subsequent all-zero branch, the reader cannot stop until every coordinate pair has seen at least t+1 zero answers in total. The first point at which this happens costs at least C_n(t+1) answers. Just before that answer there is a pair with exactly t zero answers; otherwise every pair already meets the quota or the next answer cannot complete it. Keep the branch up to that node, then answer one whenever the algorithm asks a coordinate in this pair and zero outside it for t more reads. The pair word is consistent by spending exactly its t lies on the earlier zeros in the pair. The zero word remains consistent by spending at most t lies on the new ones. Thus the strategy must ask at least one more query, giving e+(C_n(t+1)−1)+t+1. This matches the upper bound and is unaffected by any optional checks on larger-support masks.

## General named-witness formula

Let an arbitrary finite promise set of binary words contain the specified candidate y and at least one rival. For each rival x take the nonempty support E(x) of x XOR y; these are the edges of a hypergraph H on named query sites. Let τ_K(H) be the minimum sum of integer nonnegative site quotas b_i with Σ_(i∈E) b_i≥K for every edge E. Then the exact adaptive cost is τ_(t+1)(H)+t+e, and the exact fixed cost is τ_(2t+e+1)(H). Subtract the target bit from every answer. The same quota strategy works, and the same adversary follows the target transcript until the last unprotected support is about to reach K, then answers oppositely on that support alone. Only inclusion-minimal rival supports matter. This explains why the singleton, disjoint-pair, balanced-panel complete-graph, and named interval-candidate tests all have the same adaptive error surcharge but different base prices.
