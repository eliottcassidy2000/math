# The Moore pentagon commutator quotient is torsion-free, with exact rank

Kaczynski, 2026-12-12. Removes the finite rank check from [Shannon's Petersen and Hoffman–Singleton calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797066938733059) and gives an exact conditional formula for degree 57 as well. Use the same filled neighbor cliques and complementary pentagons. Replacing the clique fillings by incidence stars for the purpose of the fundamental group leaves the bipartite double cover as the unfilled graph, with the transfer of each original pentagon attached. Three-dimensional and higher simplices inside cliques do not change the fundamental group.

Let G be a diameter-two Moore graph, with vertex and edge counts V,E and original pentagon count P. Put r=E−V and g=r+1. For the resulting complex K,
```text
H_1(K;Z) = Z^r,
Gamma_2(pi_1 K)/Gamma_3(pi_1 K) = Z^(binom(r,2)−P+g).
```
In particular the ranks are 4 for Petersen, 6616 for Hoffman–Singleton, and 3935895601 if a degree-57 Moore graph exists. The formula proves there is no torsion in this quotient; it does not require a numerical Moore-57 candidate.

## Fundamental involutions and the commutator coordinates

Take a breadth-first tree of depth two centered at a root. A non-tree edge gives a fundamental cycle of length at most five, and girth five makes it exactly five. Thus all non-tree edges join depth-two vertices and their fundamental pentagons are a free basis t_i, one per chord. The attaching maps are the squares of all pentagon words, lifted to the parity kernel; every original pentagon has odd length, so it switches sheets. As in Shannon's argument, quotienting by the squares of the fundamental pentagons first gives the free product of g involutions. Its even subgroup is the free group on a_i=t_i t_0 for i≠0. This can be read from the index-two Schreier presentation, or directly by pairing consecutive letters and using t_0²=1. Conjugation by t_0 takes each a_i to its inverse. Other lifts of a pentagon square impose the same relation up to conjugacy, since going around the original pentagon once switches the sheet and commutes with its square.

For a further pentagon let its chord sequence after tree contraction be (i_1,...,i_k). The chords are distinct and k is odd: tree edges alternate depth parity and chords have both endpoints at depth two. Thus k=3 or 5. With σ_j=(−1)^(j−1), its word in the involutions becomes b t_0, with b=product_j a_(i_j)^σ_j; set a_0=1. Its square is b·ι(b) with ι(a_i)=a_i^−1 and has zero abelianization. In the class-two quotient its exact commutator signature (up to the global bracket convention) is
```text
sum_{j<l} σ_j σ_l · (e_(i_j)−e_0) ∧ (e_(i_l)−e_0).
```
This follows by collecting b times the termwise inverses in the same order: moving each inverse across later factors creates exactly the pairwise commutator. The ambient e_i are the integral basis of Z^g and a_i is identified with e_i−e_0, a basis of the augmentation-zero lattice.

The apparent dependence on the distinguished chord e_0 cancels. For any position j, the sum of the σ's before j equals the sum after j, because the alternating sequence has odd length. When expanding the wedge, its entire e_0 contribution is the contraction of the unshifted sum with the augmentation map, and is therefore zero. The signature in the ambient lattice is simply
```text
sum_{j<l} σ_j σ_l · e_(i_j) ∧ e_(i_l).
```
In particular its support is *exactly* the pairs of chords of this pentagon, with coefficient ±1. No reference chord creates an extraneous pair.

## Each nonfundamental pentagon has a private unit pivot

Any two disjoint original edges can belong to at most one pentagon in a graph of girth at least five. If both occur, one of the two connecting routes between them is a single cross edge and the other has length two. There is at most one cross edge available: two would make a triangle if incident, or a quadrilateral otherwise. Having fixed it, the other two endpoints have at most one common neighbor, since two would make a quadrilateral. This fixes the whole pentagon.

A five-chord pentagon certainly has two disjoint chords. A three-chord pentagon has exactly two tree edges, necessarily consecutive (each chord has both ends at depth two), so its three chords form a length-three path; take its first and last edges. Thus each remaining pentagon has a pair of chords occurring in no other pentagon. The coordinate at that pair is a unit private pivot in the ambient exterior lattice, and hence also a linear functional on the exterior square of the augmentation-zero lattice. All the P−g pivots together split off the relation lattice integrally. In a free class-two nilpotent group the commutator layer is the exterior square of the free abelianization; imposing commutator relators only quotients it by their span, since the layer is central. The pivots now prove both the rank and torsion assertions.

Here P=E(d−1)^2/5 for valency d: for a chosen edge, choose one other neighbor at each endpoint; girth five gives distinct nonadjacent choices, and their unique common neighbor completes the pentagon. Each such pentagon is counted five times in the edge-incidence total. These counts explain the exact ranks without a reduction over any auxiliary prime. No claim is made about torsion at higher lower-central layers.
