# The Petersen fifteen in two geometric frames

The three objects here are a state set, a geometric adjacency, and a chosen
motion. The first two are canonical in the frames described below; a
15-cycle is extra data, not a geometric symmetry.

## The dodecahedral quotient

Write f²=f+1, s=f−1. Representatives of the antipodal pairs of a regular
dodecahedron are, in order,

    0 (1,1,1)    1 (1,1,−1)    2 (1,−1,1)    3 (1,−1,−1)
    4 (0,s,f)    5 (0,s,−f)    6 (s,f,0)     7 (s,−f,0)
    8 (f,0,s)    9 (f,0,−s).

The five inscribed cubes have antipodal representative sets
0123, 0579, 1478, 2469, 3568. To check each cube, choose signs so that the
last three representatives have dot product −1 with the first. Then all
six pairwise dot products are −1, so the four points and their negatives
form a cube. Label a representative by its two cube memberships; in order:

    01 02 03 04 23 14 34 12 24 13.

All vectors have squared norm 3. Substitution using f²=f+1 gives absolute
dot product 2f−1 for disjoint labels and 1 for distinct intersecting
labels. The edges are precisely the shortest distances (2/f). Thus the
antipodal quotient is literally the graph of disjoint duads on five
letters, KG(5,2), i.e. Petersen.

There are 15 quotient edges. Each edge is a pairing of four letters, with
one omitted letter. For a fixed omitted letter its three edges do not
meet, so the five triples are independent sets in the line graph. A
chosen cyclic shift of length 15, with the omitted letters marking the
residue mod 5, makes the fifth iterate into five triangles. These are not
five triangles of the physical line graph. In the physical comparison
atlas the simple base pentagons have a transposition as return and hence
cycle lengths 5 and 10, not 15.
See [four-seam transport](https://github.com/eliottcassidy2000/math/commit/a2e512d6df9028f17c5034598cdb226904907a7a).

## Two face atlases, not one unmarked set

The 12 dodecahedral faces give six quotient pentagons, in representative
indices:

    04376 04528 06198 15276 15439 27398.

A pentagon on the five cube labels corresponds to a Petersen pentagon by
taking its duads in step-two order. In that description the six face
pentagons, read up to dihedral equivalence, are

    01234 01342 01423 02143 02314 03124.

These have the same permutation parity; odd relabeling swaps the six with
their complementary six. Parity is well defined because the dihedral
group of a pentagon lies in A5. This is a genuine pair of converse charts,
not a distinction visible in the abstract unmarked Petersen graph.

## A 5-torsion chart with the identical fifteen states

For an elliptic curve in characteristic different from 5, use geometric
5-torsion and put X=P(E[5]) (six lines). In PSL2(5) the setwise stabilizer
of {0,∞} is the Klein four x↦x, −x, 1/x, −1/x, and its three orbits
on X are {0,∞}, {1,−1}, {2,−2}. Each pair has one nonidentity element
fixing it pointwise. The action is transitive on unordered pairs: PGL2
is transitive and the pair stabilizer in PGL2 contains a nonsquare
determinant (x↦2x). Therefore every pair belongs to exactly the matching
given by its own Klein-four stabilizer. The 15 pairs form five canonical
perfect matchings, indexed by the Sylow-2 subgroups.

Under PSL2(5)≈A5, a Klein four fixes its own index and acts regularly on
the other four. The nonidentity pointwise fixer of a pair gives a pairing
of those other four. This identifies the unordered pairs in X, equivariantly,
with the 15 Petersen edge marks. It uses geometric torsion, not rational
torsion; to descend this dictionary retain the Galois action. PGL2(5)≈S5
has no element of order 15, so the extra 15-motion is not a choice of
projective linear frame. This dictionary does not identify the Ogg-prime
list with Mazur's list.

The flat/spherical split is provided by the sign of 1/p+1/q−1/2:
the self-dual square case has the self-dual tetrahedral type on the
spherical side; the triangular/hexagonal dual pair splits into the
octahedral/cubic and icosahedral/dodecahedral dual pairs. In degree 3
the last permitted odd face length is exactly 5. That explains where the
first Fermat 5 can appear in this chart, not why other Fermat numbers
are composite. The related tournament fiber 1,1,1,5 marks a cut orbit,
not a geometric identity with any of these covers.
