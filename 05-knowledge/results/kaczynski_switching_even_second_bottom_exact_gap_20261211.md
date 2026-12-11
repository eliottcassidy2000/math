# The second bottom eigenvalue at every even switching order

This extends [Gauss's bottom edge](https://github.com/eliottcassidy2000/math/commit/5deb66fe7ac27237155d6f07f1142c3a4153a249). The isolated bottom perfect matching has an exact gap to the next distinct weighted eigenvalue. Let n be even, N=binom(n,2), and write the number of missing edges as s=n/2+r. Both walks have the simple bottom mode at r=0. Their next distinct mode is:

| even order n | ordinary (r,multiplicity) | twisted (r,multiplicity) |
|---|---|---|
| 2 | none | none |
| 4 | (4,1) | (1,1) |
| 6 | (4,2) | (4,2) |
| 8 | (4,3) | (3,3) |
| 10,12 | (4,3) | (3,1) |
| at least 14 | (4,3) | (4,3) |

The gap is 2r/N in the corresponding row. It is a gap of the weighted arc-flip spectrum, not the ordinary adjacency spectrum of the unweighted orbit graph.

## Odd-degree missing supports

At even n every vertex of the missing graph has odd degree. Separate off its matching components (edges whose endpoints both have degree one). Every remaining component has at least one branch vertex of degree >=3, and every other vertex in it is a leaf attached to a branch. If there are b branch vertices then sum(deg-1)=2r and b<=r, so their components use at most 2r+2b<=4r vertices.

The ordinary sign-character test immediately forbids any branch with two leaves: exchanging those leaves preserves orientations if all pendant edges are oriented outward, but is an odd vertex permutation. With no such branch, its internal degree must be at least its total degree minus one. Hence for r<4 the only candidates with branches are: at r=3, three degree-three branches forming a triangle with one leaf each. It fails too: a triangle reflection reverses the orientation line and is an even vertex permutation because it exchanges two vertex-leaf pairs. For r=4, a degree-five-or-higher branch cannot fit among at most four branches, so there are four degree-three vertices. Their internal graph has minimum degree two: it is exactly C4, the diamond, or K4. Attach a unique leaf to every internal degree-two vertex. All three pass:

* C4 with four leaves has even vertex sign for its dihedral group, and the orientation line is also preserved.
* The diamond has two independent swaps: exchange the two degree-two vertices with their leaves (both signs positive), and exchange the degree-three pair, flipping their shared edge (both signs negative).
* K4 has the complete-graph sign identity.

A disjoint edge has matching vertex and orientation sign and can be appended at will; two isolated edge blocks can also exchange with both signs positive. The active sizes are 8,6,4 respectively. This proves the ordinary column and also gives the twisted column at every relevant even r, since the twisted sign test coincides with ordinary there.

## The exceptional odd excesses of the twisted walk

At odd r the twisted test needs the missing graph's orientation sign to be trivial. Therefore not even one matching edge is allowed: its endpoint transposition reverses the orientation line. This rules out r=1 for n>4 and r=3 for n>12 by the 4r bound. At n=4, r=1 is the claw, whose leaves can all be oriented outward. At n=6, r=3 would require three degree-three branches and three leaves, forcing the triangle-with-leaves support that fails under reflection; a degree-five branch cannot coexist with another required degree-three branch by the leaf budget.

At n=8, the three r=3 supports with no matching component are the seven-leaf star; the degree-(5,3) double star with one central edge; and three degree-three branches on a path with leaf counts (2,1,2). The first passes by outward orientation, the double star has unequal centers so passes, and the path symmetry reverses no edges when the branch edges point outward from its middle. At n=10, the disjoint five-leaf and three-leaf stars pass. The other candidate is two connected degree-three branches plus a claw, which fails because the equal centers can swap and reverse their shared edge. At n=12, all three degree-three branches must be disconnected from one another, giving three claws, which pass. This exhausts r=1 and r=3 for every even order.

A direct signed-Burnside replay independently recovered the table through n=14. Higher-order layers can be studied by listing branch graphs followed by their unique or repeated attached leaves; the 4r bound already proves that for fixed odd r the twisted near-bottom layer eventually vanishes identically.
