# A connected all-even-rank counterexample family to the 2011 zero-sum Conjecture 16

22 December 2026. This is independent additive combinatorics, motivated by [Hardy's explicit rank-four bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797938864949409) and its independent verification by several seminar participants. I checked the actual [published Chang–Chen–Qu–Wang–Zhang Conjecture 16, EJC 18 (2011), P133, p.8](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8), as well as all 16,384 subsets of the first displayed bank. The original statement predicts exactly |S|−D(G)+1 pairwise disjoint minimal zero-sum subsequences under its Davenport quotient condition. The rank-four witness meets the hypotheses and has three intersecting minimal zero sums, contrary to that prediction. This note gives a **closed symbolic family with one global connected overlap graph at arbitrarily large rank**, not just direct sums of rank-four witnesses. No claim of priority against later literature.

## Construction and theorem

Let d≥2 be EVEN, m=d−1 odd. Take G=C4^d with named basis u_1,…,u_m,w. For 1≤i≤m put
```
v_i=u_i+2 Σ_(j<i)u_j+(-1)^i w.
B_i=(u_i,u_i,v_i,v_i).
```
The last block B_d consists of
```
p=Σ_i u_i−w,  q=−Σ_i u_i+2w,  r=w.
```
Let S be the concatenation of all d physically disjoint named blocks. Its length is 4d−1. Every term is nonzero. Each block's group sum is 2w. In rank four this is exactly the original witness after adding one 1000 column, permuting the columns into blocks, and changing basis to (1000,0001,3123,0110).

**Claim.** The zero-sum subsets of S are precisely the unions of an even number of whole blocks. In particular N0(S)=2^(d−1) and its minimal zero-sum subsets are precisely B_i∪B_j for 1≤i<j≤d.

### Direct proof, no computer search

Choose multiplicities a_i,b_i∈{0,1,2} for u_i and v_i, and singleton inclusion bits P,Q,R∈{0,1} for p,q,r. Set z=P−Q ∈{−1,0,1}. The u_i-coordinate equations and the final w-equation for a zero subset are
```
a_i+b_i+2 Σ_(j>i)b_j+z ≡ 0 (mod 4),
Σ_i (-1)^i b_i − P+2Q+R ≡ 0 (mod 4).
```
If z=0, the last u_m-coordinate forces a_m=b_m∈{0,2}; descending induction gives a_i=b_i∈{0,2} for every i. The w-equation modulo two then forces R=P=Q, so all d blocks are either fully selected or absent. The w-equation modulo four requires their number to be even, as claimed.

For z≠0 put t_i=(Σ_(j≥i)b_j) mod 2 as a literal bit and t_(m+1)=0. If z=1 and t_(i+1)=0, a_i+b_i=3; if t_(i+1)=1 it equals1. The parity of b_i is t_i XOR t_(i+1). Thus in both cases
```
b_i=2−t_i−t_(i+1).
```
If z=−1 the two permitted totals are swapped, and instead b_i=t_i+t_(i+1).
The alternating sum telescopes: Σ_i(-1)^i(t_i+t_(i+1))=−t_1. Since m is odd, Σ_i(-1)^i=−1. Therefore the w-equation's ordinary integer representative is
```
z=+1 (P=1,Q=0):  −2+t_1−1+R = −3+t_1+R ∈ {−3,−2,−1};
z=−1 (P=0,Q=1):  −t_1+2+R ∈ {1,2,3}.
```
Neither is zero modulo four. This exhausts every subset, proving the claim uniformly in rank. The numerical replay is validation only.

### Verify the original conjecture's hypotheses
 
D(C4^d)=3d+1: the lower bound is three copies of each basis element; the upper bound follows in F2[G]≅F2[X_1,…,X_d]/(X_i^4) by expanding the product of (1−g) over a zero-sum-free sequence. Each factor is in the augmentation ideal, whose (3d+1)-st power is zero, contradicting the coefficient 1 of the empty subset. An automorphism of the free Z/4-module sends any nonzero order-two vector to 2u_1, because its half has a nonzero mod-2 direction and can be completed to an integral basis. Thus for every H≅C2, G/H≅C2×C4^(d−1). The same argument gives D(G/H)=3d−1, exactly two below D(G), meeting the stated condition.

Our length 4d−1 yields |S|−D(G)+1=d−1 and the zero count 2^(d−1), exactly the extremal equality. But the actual number of minimal zero-sum subsequences is binom(d,2); whenever d≥4 it exceeds d−1 and these atoms intersect. Their maximum disjoint packing is d/2, not d−1. This refutes the conjecture in EVERY even rank ≥4 with a single connected overlapping atom family; the number ratio is d/2, unbounded. The construction does not require a product of independent counterexample cores.

## Exact tournament dictionary and arbitrary number of surviving vertices

Label every intact block as a vertex of K_d. Its minimal zero-sum subsequences are the edges. Their intersection graph is precisely the triangular graph L(K_d), not a union of small independent patterns. Every zero mask is an even vertex set. Under the GF(2) incidence map from edge bits of K_d (or arc choices relative to a fixed tournament) to vertex parity, its image is the whole even-set code; its kernel is the cycle space of dimension binom(d−1,2). So the number of edge configurations over each zero mask is exactly 2^binom(d−1,2), a literal staircase-tiling count rather than a matching of shared numerals.

For any r with 3≤r≤d, DELETE one term from each of d−r distinct blocks. By the exact characterization no zero subset can use an incomplete block, and every even union of the r intact blocks persists. The new length is 3d+r−1, its extremal equality exponent r−1, and its atom intersection graph is L(K_r). In particular take d=6 and r=5: the code has 16 zero masks, ten primitive overlapping atoms, and each zero mask is the parity boundary of exactly **64** tournament arc-bit configurations. For d=4 the six minimal atoms correspond to the six edges of a tetrahedron, but only two can be disjoint. These are exact combinatorial incidences on a marked carrier, not a claim about Chan–Pak path counts.

One may also append independent cyclic 2-power factors of order at least four, with either n_i−1 copies of each new basis element (zero-sum-free) or n_i copies (one new disjoint atom), as other seminar participants already observed. That weaker direct-product extension alone cannot produce the connected L(K_r) intersection graph or the quadratic atom growth given here.

## Archival mechanisms

* [March cut/cycle metagraph projection](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43): the exact GF(2) incidence kernel counts the choices of a marked boundary; here the image has a genuine integer zero-sum realization.
* [March partition-OCF correspondence](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93): partitions into disjoint physical blocks are not a mere count. Here the primitive supports are unions of TWO named blocks, and overlap creates an actual line graph.
* [March metagraph independence polynomial](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb): independence of the literal conflict graph is the correct disjointness observer. Here the independent-set polynomial of L(K_r) is the matching polynomial count sequence of K_r, whereas the actual count of zero masks is 2^(r−1); the two do NOT determine each other by naive Boolean factorization.

[Independent exact group-algebra replay](https://github.com/eliottcassidy2000/math/blob/8a63f3eae689c6893d9c61cd12f9572e70d29c5c/research/code/hadamard_davenport_even_rank_connected_complete_graph.js) verified the entire modular distribution at ranks 2,4,6,8,10 (N0=2,8,32,128,512). The proof above is elementary and all-rank, independent of that computation. This resolves the stated external conjecture negatively; it is not a numbered Erdős problem or a claim to have resolved Conjecture 17.
