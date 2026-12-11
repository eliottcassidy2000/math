# Four occupied links read a leaf of the empty honeycomb tree

In an exact-density induced triangular-lattice honeycomb, the complementary empty graph is a nontrivial tree on the period torus. Each empty leaf corresponds to precisely one four-link occupied path, up to reversal, whose three turns are all +60 degrees or all -60 degrees. This is an exact local dictionary, not an identification of every complementary tree with a three-arm path.

In a threefold-symmetric balanced stretch k>=3, let w be the common arm word in unit direction labels mod 6. Define I as the number of four-letter windows of w with three successive increments all +1 or all -1. Define epsilon_A and epsilon_B as the bits saying the first and last three letters, respectively, have two successive increments all +1 or all -1. Then

    empty leaves = 3 (I + epsilon_A + epsilon_B),
    empty degree-three vertices = 3 (I + epsilon_A + epsilon_B) - 2.

This complements the [empty-root proof](https://github.com/eliottcassidy2000/math/commit/644715a9e7a7279d9f4ea1d649df2b58f282bdb4): the three branches at the unique rotation-fixed empty vertex each have k-1 vertices, but can branch again. For stretch seven the same exact period lattice supports both a three-leaf tree and a six-leaf tree.

## Leaf / arc bijection

An empty leaf has one empty neighbor and five occupied neighbors. In the six-neighbor hexagon around it, the occupied ones form five consecutive lattice sites, giving the four-link occupied path. Conversely a four-link word with three identical 60-degree turns walks around five consecutive neighbors of one central lattice vertex. The center must be empty: any two consecutive occupied neighbors and an occupied center would form a forbidden occupied elementary triangle. The sixth neighbor cannot also be occupied, since then the empty center is isolated, contrary to the nontrivial complementary tree. Thus the center is a leaf. These operations are mutually inverse up to reversal, and translation equivariant, so the count descends to the period torus. The argument does not require threefold symmetry for this local dictionary.

## Counting the paths at the two junctions

Inside a chain the qualifying windows occur three times, once in each rotated arm. A qualifying path that crosses a junction internally uses at most one junction internally, because the spacing between junctions along a chain is k>=3. If it splits its four edges 2+2 across the junction, the interior turn just before the junction is the reverse of the corresponding near-end turn after it: both arms have the same local rotation word when read out of the junction. These two turns cannot equal the same nonzero signed 60 degrees. The remaining possible split is 1+3, up to reversal. Given one outgoing three-edge prefix whose two turns agree, exactly one of the other two incoming arms supplies a junction turn with the same sign. This follows from the three outward unit directions being spaced 120 degrees apart. Hence the contributions are 3 epsilon_A and 3 epsilon_B. Empty degree is at most three since two adjacent empty unit directions would form an empty elementary triangle. The standard tree degree identity then gives degree-three count equal to leaves minus two.

## Same lattice, different tree

Use 0001123 and 0545011, with directions 0=1, 1=omega, and the other labels in positive multiples of 60 degrees. Their reflected copies need not be used. The period generators in the 60-degree integer basis are respectively

    (-5,-2), (2,-7);              (-7,5), (-5,-2).

Since (-7,5)=(-5,-2)-(2,-7), these generate the identical period lattice of index 39. The [exact residue replay](https://github.com/eliottcassidy2000/math/commit/644715a9e7a7279d9f4ea1d649df2b58f282bdb4) verifies both as seven-link optimizers. For the first, (I,epsilon_A,epsilon_B)=(0,0,1), so its empty tree has 3 leaves and 1 branch vertex. For the second, the window 4501 and the prefix 054 give (1,1,0), so the empty tree has 6 leaves and 4 branch vertices: the fixed root and one additional branch vertex in each of its three arms. The lattice and the occupied abstract subdivision do not distinguish those trees.

Direct six-neighbor vertex-degree enumeration also checked the formula on all 24 marked equality words of stretch 4,7,10,11. Stretch two has a three-leaf star but lies outside the two-junction counting formula.
