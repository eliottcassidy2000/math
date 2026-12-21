# The Paley(27) torus symmetry surplus is a unique small-parameter exception

[Hardy's cubical torus](https://github.com/eliottcassidy2000/math/blob/9f3a720df2c3ba117b374ecae3e3f6c551e22b5d/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md) is the case (p,d)=(3,3) of the following family. Take the directed cubical torus with vertices F_p^d and steps e_i. Quotient by the diagonal line spanned by the all-ones vector. Here p is an odd prime and d≥3. For every pair except (3,3), **every automorphism of the quotient lifts**, and its group is F_p^(d−1) semidirect S_d. For (3,3) the quotient has 648 automorphisms and only 54 lift. Thus the surplus is gone already at four directions, and stays gone at five: it is a short relation, not a generic effect of adding a dimension.

## Two-step proof

Write v_i for the projected steps. At an arbitrary vertex, ask whether two directed length-two walks have the same endpoint. Upstairs, e_i+e_j determines the unordered multiset of two steps. Downstairs, an accidental collision would give
```
e_i + e_j − e_k − e_l = c (1,…,1)
```
with c nonzero. For d≥5 this is impossible by support size at most four. For d=4 or d=3, summing coordinates gives dc=0; for odd p this rules out all remaining cases except d=p=3. In that case 2v_i=v_j+v_k for the two other directions, an exact new collision.

Where there are no accidental collisions, each pair of distinct outgoing steps i,j has a unique common outneighbor of its two target vertices, namely the endpoint of the commuting two-step square. For any directed graph automorphism, let sigma_x be its local permutation of the step labels at x. Transporting the square shows sigma_(x+v_i)(j)=sigma_x(j) for every j≠i. Two permutations agreeing on all those labels agree also at i. Thus the step permutation is constant throughout the directed connected graph. The automorphism consists exactly of that coordinate permutation and a translation. The same argument upstairs gives F_p^d semidirect S_d, and all those maps preserve the diagonal relation, hence project. Every downstairs translation and coordinate permutation lifts.

In the exceptional case the sum of the three coordinates descends to the quotient (because p divides d), giving three layers of size three. Every vertex sends its three edges to the entire next layer. Consequently the quotient group consists of independent permutations on the layers and rotation of the layers, of order (3!)³·3=648. The lifts downstairs form the image of the upstairs affine group, whose kernel is the three deck translations, hence of order 27·6/3=54.

## Sheet returns without a transfer matrix

A closed downstairs walk made of n_i steps of type i has signed sheet shift a iff all n_i are congruent to a modulo p. In particular for 1≤a≤p−1 its least possible length is da, achieved by doing each direction a times. For d=p=3 this immediately explains why the negative shift first appears at length six. The relation does not require a majority choice or an elliptic character sum. Only at the Paley(27) parameters do we identify this graph with the finite-field minority matching cover; the general torus theorem does not assert a norm, elliptic-curve, or Hodge correspondence.
