# The 27 and 125 cubes: a sharp affine-plane lift and two Pollock ports

This combines the archived [Paley-27 and Moore transport](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/paley27_moore_pollock_transport_20261209/README.md), [its Pollock singleton](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/paley27_moore_pollock_transport_20261209/POLLOCK.md), [the 125-label affine panels](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md), and [Petersen's five omission colors](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/moore_3_5_15_interpolation_hinge_spc_20261208.md).

Keep the axes separate. Degree-two Moore graphs are odd cycles, with C5 the diameter-two case; the degree-three diameter-two example is Petersen. The five labels in its duad model are global colors, not degrees or vertex counts. The old 125 labels belong to one proposed half-panel of the hypothetical degree-57 model. For comparison we give 27 labels the *same incidence template*, not the Paley tournament's arcs. The prime 3 does not literally stand for graph degree 2, nor 5 for degree 3. See the original [Hoffman–Singleton paper](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).

## 1. The minimum square-free lift of the q³ panel

For odd prime q, use point labels (x,z) and plane labels (a,c), where x,a∈F_q² and z,c∈F_q. Join by z=a·x+c. Each panel has q³ labels, and each label has q² neighbors. Two points with different x have q common neighbors. In any s-sheet graph cover, from each fixed lift of the first point the q two-step paths lift to q endpoints over the second point. If s<q two endpoints coincide and give a 4-cycle. Thus *every* cover with no 4-cycles needs at least q sheets.

This is sharp. Lift by a new vertical coordinate, imposing
```
z = a·x+c,   w = a·Mx+d .
```
Here the lifted plane is (a,c,d). This is a graph cover: for each old edge and a chosen endpoint sheet the other sheet is uniquely determined. The two-step return equations determine a uniquely whenever x−x' and M(x−x') are linearly independent. Hence the lift is square-free exactly when M has no eigenline over F_q.

In fact **every** square-free q-sheet cover of the panel completes to an affine plane of order q². Partition lifted points by x into q² columns, each of size q². Points in distinct columns have a unique common lifted plane because the q lifted paths exhaust all q sheets. Points in the same column have none, by the base equation when z differs and by local bijectivity when the points lie over the same base point. Adjoin each column as a vertical line. Every line has q² points, and every two points now have a unique line. To see the affine parallel axiom directly, through a point off a given line there are q² lines joining it to that line; there are q²+1 lines through the point in total, so exactly one is disjoint. In the explicit lift the irreducible quadratic model is the usual biaffine panel over F_(q²) before adjoining vertical lines. This does not require a putative Moore-57 graph.

## 2. What the old quarter-turn actually does at 3 and 5

For the matrix M(x,y)=(−y,x), the characteristic polynomial is X²+1. At 3 it is irreducible: the 27-label panel lifts in three sheets, to 81 points and 81 nonvertical lines, without squares. At 5 it splits, with two eigendirections. This is the familiar minus-one square distinction (3 and 5 are the first two Fermat primes); it does not extend the list of Fermat primes.

For an eigendirection, there are q²(q−1)/2 unordered pairs of distinct column addresses. For each pair there are q³ pairs of lifted points with the consistent second read, and each such pair has q common lifted planes. Thus every eigenline contributes q⁶(q−1)²/4 squares. At 5 the plain quarter-turn produces exactly **125,000** squares. Replace it by M(x,y)=(2y,x): X²−2 is irreducible mod 5, and the **125-label panel has a square-free five-sheet lift** with 625 points and 625 nonvertical lines. This lift does not solve the much stronger 13-orbit Moore-57 realization problem from the archive.

## 3. A separate but exact Pollock comparison at the same two cubes

Write O(u)=(2u³+u)/3 for the octahedral number. On the ternary side the archived scaled port is O(3v)=v+18v³. Its derivative is a unit mod 3 and its base map mod 3 is the identity, so it reaches all residues at every 3^k by unique digit lifting; at 27 its rule is the old shear 19v mod 27.

At 5 the *unscaled* port O(u) has image {0,1,−1} mod 5. Each of the three outputs has a noncritical representative u=0,1,−1 respectively (dO/du=(6u²+1)/3 is nonzero there). Thus at every 5^k its image consists of **exactly** the lifts of those three output residues: 75 of 125, not 125. No choice of single fixed shift makes one port surjective. But the two positive auxiliary ports u=1 and u=3 contribute O(1)=1 and O(3)=19, which are +1 and −1 mod 5. Their translates of {0,1,−1} cover all five residues. Hence at 125 every residue is the sum of **one variable octahedral port and one of those two fixed auxiliary ports**, with no need to enlarge the choice set at higher quinary powers. The count of fixed shift choices, two, is optimal for this particular selector. This is a congruence statement only: using the auxiliary consumes a summand and does not supply the magnitude bounds or the seven-term Pollock conjecture; compare [Brady's large-target result](https://arxiv.org/abs/1509.04316).

Thus 27 and 125 give two exact comparisons: the old quarter-turn itself suffices at 3 but needs a different second direction at 5; the old ternary singleton is surjective while the quinary singleton needs a second selectable translate. These are distinct mechanisms, not a claimed equivalence between square-freeness and octahedral representability. Direct finite checks reproduced the two eigenlines and 125,000 square count formula at 5, and the port image counts through both fifth powers.
