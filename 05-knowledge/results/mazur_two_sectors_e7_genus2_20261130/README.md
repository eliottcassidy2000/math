# The 5 + 10 Mazur split inside a single E7 shadow fiber

The [two-sector rank reduction](../mazur_rank_seed_hyperelliptic_20261130/)
and the [E6/E7 projection](../e6_e7_hadwiger_moser_sheets_20261130/)
fit through the **graph among the lifts**, not the planar image itself.
Here E6 and E7 are root lattices. The arithmetic tag is intrinsic to the
elliptic curve, whereas assigning particular torsion labels to particular
lattice roots is a model, not a canonical arithmetic map.

## 1. The arithmetic split is parity of the torsion order

The five exact odd-order groups are
~~~
1, C3, C5, C7, C9.
~~~
The other ten are the six even cyclic groups C2,C4,C6,C8,C10,C12
and the four noncyclic groups C2×C_(2m), 1≤m≤4. Equivalently the
division is whether E[2](Q) is trivial. The
[isogeny-torsion classification](https://doi.org/10.1112/tlm3.12024)
contracts the two sectors to the exact torsion seeds 1 and C2
without changing rank; it does not identify neighboring
groups in a lattice model. Nor is this a count of ranks.

## 2. A short E7 direction contains fifteen lifts, with incidence

Keep the same short A2 direction in the previous note:
r1−r2=1, r2−r3=0 in ordinary E8 root coordinates. Join two
lifts when their difference is a root (in doubled coordinates
their dot product is 4). The E7 fiber has fifteen lifts.
Its six 5-cliques play the role of six names: each lift lies
in exactly two of them, each pair of names gives one lift,
and two lifts are joined iff the names intersect. In other
words this fiber graph is exactly J(6,2)=L(K6). The exact
coordinate replay checks this incidence at every edge.

The nine lifts retained by E6 are exactly the pairs
crossing a partition of these six names into two triples.
Their graph is the line graph of K3,3, the 3×3 rook graph.
The six extra E7 lifts are the pairs within either triple;
their own fiber graph consists of two disjoint triangles.
All fifteen have the same planar projection. Thus there is
no choice of a planar direction that marks one of them
without the transverse incidence data.

Mark one of the six names. The five incident pairs form a
star, hence a 5-clique in the fiber graph. The other ten
are pairs of five remaining names. Under **disjointness**
(not root-difference adjacency), their graph is the Petersen
graph KG(5,2). This realizes a model of the two arithmetic
sectors on a single short direction. The E6 tag and marked
name together give a finer reading:
~~~
                          In E6   Added in E7
odd sector (star)           3          2
even sector (off star)      6          4
~~~
The counts are forced. The star has three crossing pairs
and two within its own triple. The off-star crossing pairs
form K2,3, and the other four are the pair within the
two-name block and the three pairs in the three-name block.

This gives a further exact match for the six even cyclic
and four even noncyclic groups, should one want to model
them separately. In the Petersen graph the six crossing
pairs have induced graph C6: disjointness requires different
rows and different columns on a 2×3 rectangle. The four
other pairs induce K1,3, with the one pair from the small
block adjacent to each of the three from the large block.
There are six Petersen edges between these two parts.
Within the odd five, the three groups of 3-power order
(including the trivial group) and the two remaining prime
orders 5 and 7 are a possible 3+2 labelling. These finer
label assignments are possible, not forced by elliptic
isogenies or by the choice of the A2 projection.

## 3. Hyperellipticity turns both partitions into quadratic refinements

For a genus-two hyperelliptic curve the six names may instead
be thought of as Weierstrass points. Geometric Jacobian 2-torsion
is the four-dimensional space of even subsets of the six
names modulo complements; the fifteen nonzero classes are
pairs, and the symplectic form is parity of intersection.
See [Boxer–Calegari–Gee–Pilloni](https://www.math.uchicago.edu/~fcale/papers/Modular.pdf)
for the genus-two Galois description. This is a geometric
identification; the fifteen need not all be rational.

For any odd-cardinality set A of names, the formula
~~~
q_A(S)=|S|/2+|S∩A| (mod 2)
~~~
is well-defined on those classes, since complementing flips
both terms. Its polarization is |S∩T| mod 2 by the cardinality
formula for symmetric difference. For A={p}, the five
nonzero zeros are precisely the star through p, giving the
5+10 (Arf-one) reading. For A one of the two triples,
the nine nonzero zeros are precisely the crossing pairs,
giving the 9+6 (Arf-zero) E6 reading. If the marked name p
lies in A, the two forms differ by the linear functional
of the single pair A minus {p}, via the symplectic form.
So the two partitions are not unrelated counts: they are
two refinements of **the same pairing**, and changing the
refinement is precisely a linear correction.

There is an important collision with
[the repo's earlier three pentads](../moore_mazur_contacts_20261129/TORSION.md).
In that labelling its two forced stars B,C intersect at the
trivial group. The odd sector meets B in {1,C9} and C in
{1,C3}, each of size two. Since distinct stars in K6 share
only one edge, the odd sector cannot be made a third star
in that same labelling. The new genus-two mark and those
old marks cannot all be imposed simultaneously. This is
an actual incompatibility, not a failure of the 5+10 count.

Finally the lattice incidence sits *above* the planar
shadow: neither the 5-clique nor the Petersen contacts
are claimed to be unit contacts in the projected plane.
The relation to the Hadwiger construction is through which
information the projection hides, not a new plane coloring.

Replay: [check.py](check.py), [receipt](receipt.txt).
