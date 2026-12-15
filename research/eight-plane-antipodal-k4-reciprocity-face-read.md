# The eight-plane quotient is a K4 with an exact reciprocity sidecar

The plane arrangement for the [eight-plane sextic](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/why.md) indexes its planes by a cube. An edge means sharing a line. Simultaneous sign reversal is antipodal. The quotient of the cube surface is RP²: four antipodal plane pairs, six edge-orbits forming K4, three square face-orbits. Each square projects to a Hamilton cycle, not to a triangle. The **six oriented comparisons versus three square reports** is then an exact cochain problem on this geometric cell structure.

## Signed reads and the missing bit

Let edge marks lie in Z/m, with signs on reversing traversals. Gauge them by vertex differences and normalize a star from 0 to zero, leaving x on 1→2, y on 1→3, z on 2→3. With Hamilton cycles 01230, 01320 and 02130, the read is

    (A,B,C)=(x+z, y−z, y−x),   A+B+C=2y.

This matrix has Smith form (1,1,2) (it has a unit 2×2 minor and determinant of absolute value 2). The image is exactly the triples with A+B+C in 2(Z/m), via y chosen to halve the sum, x=y−C, z=y−B. The fiber is a coset of all (w,w,w) with 2w=0. It follows that:

- mod 25 and mod 31 the three face values reconstruct the entire edge frame up to gauge;
- mod 36 admissible face triples have two classes, differing by 18 on the normalized three nonstar edges;
- at every even modulus one extra triangular circulation, for example y on the triangle 013, is enough and necessary to remove the ambiguity.

This is the exact integral cochain, not a statement about the lattice pairing. The triple Walsh direction of [the actual plane intersection matrix](https://github.com/eliottcassidy2000/math/blob/a4891b320a333e69c4187399a01f1df17c40bc5b/research/hodge-eight-plane-walsh-lattice-and-saturation-bound.md) has eigenvalue 36 but is anti-invariant; its eigenvalue is not an explanation for this modular ambiguity. The Smith factor also explains why a characteristic-odd phase count cannot model all mod-two gluing.

## Quadratic reciprocity realizes every hidden phase class

Put four distinct odd primes p_v on the quotient vertices and label an undirected edge by the reciprocity defect

    (p_u/p_v)(p_v/p_u)=(-1)^(r_u r_v),   r_v=(p_v−1)/2 mod 2.

The defect bit is the edge indicator of a clique on the primes 3 mod 4. Gauge as above, now over F2. Root-gauging changes no closed-cycle parity. Every triangle has parity 1 exactly when at least two of its three vertices lie in the clique. Thus for the four triangle parities there are precisely these fibers:
1. support size zero or one: zero syndrome, five masks;
2. support size two: a weight-two syndrome indicating the two triangles containing the marked edge, one mask for each of six syndromes;
3. support size three or four: the all-one syndrome, five masks.

These are all eight cycle classes of K4. The three Hamilton square reads only see the two-dimensional quotient by the odd-triangle bit. Indeed a clique supported on a single edge gives 1 on the two Hamilton cycles containing that edge and 0 on the other. Opposite edges give the same three square reads, since they occur in the same two Hamilton cycles; a triangle through exactly one of those two edges separates them. For the all-zero square report the zero and all-one triangle syndromes both occur. Hence the missing bit is realized by genuine reciprocity defects, not just formal edge signs. Any desired support mask comes from four distinct primes from the two residue classes, by Dirichlet or by choosing from a short bank.

For a concrete *same-square* alias, use (31,3,101,109) versus (101,109,31,3): the support edges 01 and 23 are opposite, every Hamilton read ties, and the triangle 012 separates. The common square triple gives no clue which of the two opposite comparisons is responsible.

This imports the archived [odd/even tournament read distinction](https://github.com/eliottcassidy2000/math/blob/91602d899f6b6e8c202ab6a1be362b2d6fe61415/research/tournament-cycle-parity-odd-even-entropy-polygon.md) on a cell complex supplied by the actual fourfold. The new calculation concerns the cochain of reciprocity *defects*, not an identification of Legendre symbols with Picard–Lefschetz actions. The paired A2 contact monodromy needs its own [marked-root calculation](https://github.com/eliottcassidy2000/math/blob/b4eb01da35b4086f67e0135c353db3ba59fba281/research/eight-plane-paired-a2-discriminant-marked-root.md).
