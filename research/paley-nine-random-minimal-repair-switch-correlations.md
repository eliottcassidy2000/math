# Exact random-switch probabilities in the nine-clock

In the [nine-clock exchange graph](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md), a uniformly chosen minimal **distinct** oriented repair is a uniform spanning tree of KG(6,2). This also equals the uniform-history law here because each final tree has 14! histories. The following probabilities keep two named direction-pair switches, rather than multiplying separately averaged weights.

Each individual allowed switch has probability **14/45**, since a tree has fourteen edges, the graph has forty-five, and the group acts transitively on its edges. Two incident allowed switches occur together with probability **(14/45)²−(7/45)²** if their other ends are adjacent in the exchange graph, and **(14/45)²−(6/45)²** otherwise. If the two switch edges are disjoint, let k and l count the two opposite matchings of exchange adjacency between their endpoints: for edges ab, cd, put k=A_ac+A_bd and l=A_ad+A_bc. Their occurrence probability is
```
(14/45)^2 − [(k−l)/45]^2.
```
Thus independence holds exactly for the disjoint pairs with k=l. All these formulas refer to the named exchange graph, not just its degree or the scalar spanning-tree count.

Proof. The adjacency matrix A has eigenvalues 6 on constants, 1 and −3 off constants. The Laplacian pseudo-inverse on the zero-sum space is (8I+A)/45: on eigenvalues 1 and −3 this gives exactly 1/5 and 1/9. For a directed edge e=ab put b_e=e_a−e_b. The relevant bilinear pairing is b_eᵀ(8I+A)b_f/45. Its diagonal is (16−2)/45=14/45. For incident edges ab and ac it is (8−2+A_bc)/45=(6+A_bc)/45; for disjoint edges it is (k−l)/45. The determinant formula follows by differentiating the weighted matrix-tree cofactor in the two named edge weights, or by applying the rank-one determinant lemma twice. Reversing either edge flips the off-diagonal sign but not its square.

This is a rooted two-point observable for the repaired sphere ensemble, not a statement about an unmarked surface invariant.
