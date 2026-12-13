# All sufficiently large odd seam registrations satisfy the edge-count threshold

Let n=2k+1. A named path layer is a linear forest on the bipartite comparison graph. Delete the identity seam and a second permutation seam π, with m moved names. For **every sufficiently large odd n**, the exact number of layers is
```
                  k if m ≥ k,       k+1 if m < k.
```
This handles arbitrary mixed cycle types. The proof also works if the omitted comparisons are the identity seam and any set containing a k-edge matching off that seam. The large-width cutoff is not explicit here; the argument does not by itself cover the finite gap after the [complete census through width 43](https://github.com/eliottcassidy2000/math/commit/7fd4549a54b8abc70ef232f6d52e5662d70bbb9d).

The new step uses the **near-bipartite** Hamilton decomposition theorem, not the global degree threshold. It complements [Gauss's no-transposition construction and finite census](https://github.com/eliottcassidy2000/math/blob/7c4eb8bea7da84e0e77fa4a4bacb9b0d11913948/research/gauss_odd_registered_seams_rainbow_crown_and_unit_pairing_20261213.md) and the [zigzag construction for involutions and many mixed registrations](https://github.com/eliottcassidy2000/math/commit/3e53d2a6b8a08939729de9c34d5d3c7f5505be66).

## One balancing vertex converts the path problem into a cycle problem

The crown K_(n,n) minus the identity is 2k-regular. If m≥k, choose any k nonidentity edges of the second seam; they form a matching F. For the moment remove just F from the crown and put all other omitted comparisons back. Its 2k endpoints have degree 2k−1 and all other vertices have degree 2k. Add one vertex x adjacent to those 2k endpoints, restoring 2k-regularity everywhere, including at x.

The new simple graph has N=2n+1=4k+3 vertices and even degree D=2k=(N−3)/2. Place x on the left. The sides have n+1 and n vertices, within 1/2 of N/2. There are exactly k edges inside the left part (from x to the k left endpoints) and none inside the right part. This is ε-bipartite in the sense of [Csaba, Kühn, Lo, Osthus and Treglown, Theorem 1.5, *Proof of the 1-factorization and Hamilton decomposition conjectures II: the bipartite case*](https://arxiv.org/pdf/1401.4164#page=5) for all sufficiently large N. Indeed its stated conditions are |parts| strictly between N/2−1 and N/2+1 and each internal edge count at most εN²; it allows odd N when D is even. Its other bound D≥(1/2−ε)N follows from N≥3/(2ε). The theorem gives a Hamilton decomposition into k cycles.

Delete x from each cycle. These are k spanning paths that partition the original crown minus F. Each path has endpoints in opposite comparison sides, as required by its even number of vertices. Deleting any further omitted comparisons only cuts paths; it cannot create cycles. Thus it gives k named path layers for the desired support. At the tight edge budget m=k the paths are spanning and the conversion is reversible: add x and join both endpoints of each path to it. Every endpoint used is a degree-deficit vertex, because each Hamilton path has degree two elsewhere.

## The lower bounds and the cutoff issue

There are n(n−1)−m retained comparisons and each layer has at most 2n−1 edges. Hence m<k rules out k layers. The degree bound gives at least k layers even when m=n. There is always an upper bound k+1 by restricting a Hamilton decomposition of the complete even square K_(n+1,n+1), which follows by pairing adjacent cyclic shifts, then removing one row and one column.

The degree of the balanced graph is **below** the general Hamilton decomposition threshold floor(N/2)=2k+1. Its almost bipartite partition really is needed to justify this proof. The cited theorem is asymptotic, so the result eliminates arbitrarily large counterexamples to the mixed threshold without eliminating an exceptional finite width. This is about named path layers, not the comparison degree or integral precision of an unmarked tournament product.
