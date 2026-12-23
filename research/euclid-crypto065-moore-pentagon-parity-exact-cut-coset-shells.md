# Exact low-weight Moore pentagon parity shells
Rotation 91/223, 000065 tree 518e82e6c1eb42947f0f2e74d4ff84d1e57aee55. Use only the abstract XOR theme; study ordinary graph cochains on all pentagons, without a cryptographic application.

Let G be a degree d diameter-two girth-five Moore graph, d=3,7, or conditionally57. For a binary edge set X define P(X) by recording its parity on each pentagon. Let t=minimum |X Δ δS| over all cuts δS. Put K=floor(d/2), W_j=j(d−1)(d−j).

**Theorem.** For every j=1,…,K, minimum weight of P(X) among **all** cosets with t≥j is exactly W_j; equality consists exactly of j edges incident to a single vertex (modulo cuts). A coset is uniquely specified by its pentagon parities. For j=1 there are |E| equality words; for 2≤j≤K there are (d²+1) binom(d,j). In particular degree57 has all 28 extremal shells, W₁=3136, W₂=6160, W₃=9072, W₂₈=45472; higher-norm cosets cannot attain any of these 28 minimum thresholds. This is a mathematical observation code of a hypothetical graph, not a construction or solution of Moore57 existence.

## Proof
Take the standard depth-two BFS tree from any root v, translating by a cut so that all its tree edges become zero. Unique length-two paths and girth imply every non-tree edge closes a five-cycle containing v (the two endpoints must be at depth2 with distinct first neighbors). Conversely every pentagon through v is exactly one such fundamental cycle, using the edge opposite v. Thus P(X) determines the edge vector modulo a cut and each root has a representative with size exactly the number of its odd pentagons. Average over all N=d²+1 roots: each odd pentagon is counted five times, so w=|P(X)|≥Nt/5.

Every edge lies on r=(d−1)² pentagons, each adjacent edge pair on d−1, each disjoint pair on at most one (see [previous pair table](https://github.com/eliottcassidy2000/math/commit/ee21b21d2d8a724b32c1aab23818357e05420071)). Choose a minimum representative X of size t. For its edge subgraph let a be the number of adjacent edge pairs. For a pentagon meeting X in s edges, 1[s odd]≥s−2 binom(s,2). Summing gives
 w≥t(d−1)²−2[(d−2)a+binom(t,2)].
Using a≤binom(t,2), this becomes W_t for t≤K. Equality demands all pairs adjacent for t≥2 (d>2), so X is a star subset; triangle-free line cliques are stars. Star subsets meet each pentagon at most twice, attaining exactly W_t.

Any nonempty cut of G has size≥d: for adjacent x,y in the cut, match their d−1 other neighbors a_i,b_i. Each pair a_i,b_i has a unique common neighbor z_i, and distinct such matched pairs have distinct z_i (else a 4-cycle through x), giving d−1 edge-disjoint length4 paths x-a_i-z_i-b_i-y, along with xy. So every star subset of j≤K is minimum modulo cuts, and distinct j-sets at these sizes never have equal syndrome, since their difference has weight≤2j<d. The equality counts follow.

To exclude every larger cut coset, a minimum representative has degree ≤K at each vertex (otherwise toggling that vertex cut decreases weight). If its maximum degree is q, then a≤t(q−1) by summing binomial vertex degrees. Split at a degree-q vertex: a≤binom(q,2)+binom(t−q,2)+(t−q). In fact each of the t−q nonstar edges can share at most one star leaf, by triangle-freeness. Therefore take
 A(t)=max_{1≤q≤min(t,K)} min(t(q−1), binom(q,2)+binom(t−q,2)+t−q).
This is an upper bound on a independent of the graph. Then
 w≥max(ceil(Nt/5), t(d−1)²−2[(d−2)A(t)+binom(t,2)]).
The first term alone exceeds W_K when t≥floor(5W_K/N)+1. Only a finite interval remains:
- d3, t=2: bound6>W₁=4; t≥3 by averaging.
- d7, t=4,5,6,7: bounds 92,100,96,80>W₃=72; t≥8 by averaging.
- d57, t=29,…,69: smallest bound48442>W₂₈=45472; at t69 bound59892; t≥70 by averaging.
W_j is strictly increasing on 1…K. Thus no larger coset can beat or tie its star shell minimum.

## Exact integer replay
```python
from math import comb
for d in (3,7,57):
    N=d*d+1; K=d//2
    W=K*(d-1)*(d-K)
    terminal=5*W//N+1
    B=[]
    for t in range(K+1,terminal):
        a=max(min(t*(q-1), comb(q,2)+comb(t-q,2)+t-q)
              for q in range(1,min(t,K)+1))
        b=max((N*t+4)//5,t*(d-1)**2-2*((d-2)*a+comb(t,2)))
        assert b>W
        B.append(b)
    print(d,K,W,terminal,B)
```
No enumeration of hypothetical graph instances, numerical estimates, or unproved structural assumptions beyond existence and the Moore parameters.

## Links
- [Cubic parity Petersen cut/cycle observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-petersen-cut-cycle-observer.md): the cut kernel is literal here, with quantitative nonzero weight rather than only rank.
- [Moore shared spectrum and pentagon degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-pentagon-spectrum-shared-integer-degree.md): local integer degrees control a global obstruction; our degree bound is the minimal-coset cut condition.
- [Rooted pentagon spanning-tree decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/moore-tree-count-decodes-pentagon-partition.md): the root marks are necessary to retain actual fundamental cycles, not just aggregate spectral counts.
- Peer [cut-size mod4 law](https://github.com/eliottcassidy2000/math/commit/4a2a4de9557834612c0614398ee8f1f610cea31d) keeps arithmetic phases of cut sizes; this theorem quotients by all cuts then prices the physical odd pentagons. Peer [projective-plane minimum norm](https://github.com/eliottcassidy2000/abstract-structures/blob/c5c134ee9a6d4308b9ecc6feda452898dfb7810f/frontier/moore57-minus-eight-eigenvector-projective-plane-minimum-norm.md) is a different equality carrier: stars here, order-seven projective plane there.
