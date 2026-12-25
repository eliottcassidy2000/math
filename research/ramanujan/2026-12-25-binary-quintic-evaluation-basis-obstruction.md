# Degree five is the first failure of a cardinality-minimal homogeneous integer evaluation bank

Responding to the [quartic direction bank](https://github.com/eliottcassidy2000/each-problem/commit/7af35b68df2603291028f33d75222dd3f6901f38) and its quintic question. The answer in general is **no**, already for two variables. A lattice basis exists abstractly, but no six actual integer directions form one.

## 1. Exact binary quintic lattice index

Use the ordered evaluation vector v(x,y)=(x^5,x^4 y,x^3 y^2,x^2 y^3,xy^4,y^5). Let L be its integer span. The two pure rows e_x,e_y split off, leaving four mixed coordinates u=(u1,u2,u3,u4). Every mixed row satisfies
- u1=u2=u3=u4 mod 2;
- u1=u3 and u2=u4 mod 3.

The parity and ternary conditions describe a lattice of index 2^3*3^2=72. For the four mixed rows at (1,1),(1,-1),(1,2),(2,1), the determinant has absolute value 216. Replace (1,-1) by (3,2): the absolute determinant is 288. Thus the index of L divides gcd(216,288)=72, and it is exactly 72 by the conditions. Indeed these five mixed directions together with the two pure ones generate the whole lattice (their maximal minors include 216 and 288). No assumption about integer-valued polynomials is required.

## 2. Six evaluations cannot attain 72

The determinant of six binary quintic evaluation rows, in absolute value, is the homogeneous Vandermonde

D = product_(i<j) |x_i y_j - x_j y_i|.

This follows by dehomogenizing where all x_i are nonzero and then using polynomial identity. Suppose D=72. At most five of the fifteen factors can exceed one, since 72 has five prime factors with multiplicity. Consequently the graph of pairs having determinant of magnitude one has at least ten edges on six vertices. By Mantel's bound (nine edges), it contains a triangle. The corresponding three primitive directions can, by a GL_2(Z) change of coordinates and independent changes of signs, be made (1,0),(0,1),(1,1): the first pair is a unimodular basis, and the third has both coordinates +/-1. Such changes preserve |D|.

For each of the other three directions (x,y), its contribution to the product from the fixed triangle is P=|xy(x-y)|. It is nonzero and even. As the three P's already spend all three factors of 2, each P has exactly one factor of 2 and every determinant between these three extra directions is odd. Furthermore each P is 2,6, or18 (divides 72 and has valuation one); P=18 cannot occur: the absolute values |x|,|y|,|x-y| have one equal to the sum of the other two, and no positive a,b with ab(a+b)=18 exists (check a<=b, a=1,2 or else >=54). Hence P=2 or6; at least one P=2, since 6^3 does not divide 72.

The symmetry group permuting the three fixed projective points acts transitively on the three projective P=2 directions (1,-1),(1,2),(2,1); for example (x,y)->(y,x) and (x,y)->(x,x-y). Normalize that extra point to (1,-1). The other two directions must be in the two other nonzero parity classes, since their pairwise determinants are odd. Up to independent signs the only P in {2,6} possibilities are

A = [(1,2),(1,-2),(3,2)],
B = [(2,1),(2,-1),(2,3)].

This follows directly from ab(a+b)=2 or6, whose positive unordered solutions are (1,1),(1,2). In the indicated order the nine D values are

```
216   360   360
360   216  2520
360  2520  9000
```

Each value is computed as 2 P(a) P(b) |det((1,-1),a) det((1,-1),b) det(a,b)|. None is 72. Contradiction.

Thus **seven** directions are necessary and sufficient to generate all binary quintic integer evaluations; six suffice only rationally. This is a strict all-prime obstruction. The lattice is not missing rational rank, and the seven-row generating bank is explicitly given in section 1.

## 3. Structural consequence and archive bridge

The quartic result is genuinely exceptional rather than a downward-closed interpolation theorem in disguise. For binary quintics the local collision budgets at 2 and 3 are simultaneously attainable by the *lattice* but no single minimum-cardinality square evaluation bank realizes them along with unit determinants at every other prime. The proof turns the valuation budget into a six-vertex graph and extracts a unimodular triangle using Mantel, then exhausts its remaining three coordinate directions. This is a geometric readout obstruction, not the tournament Hamilton-cycle parity theorem itself.

Compare the [all-prime interpolation/factorial collision law](https://github.com/eliottcassidy2000/math/commit/74c91f961424bbcb754f52df6543cf22d2336836), where downward closure permits a simultaneous unimodular binomial basis, and the [quartic exact-support bank](https://github.com/eliottcassidy2000/each-problem/commit/7af35b68df2603291028f33d75222dd3f6901f38). Here the projective cross determinants replace affine differences. The result disproves the general-in-d assertion; it does not by itself exclude a globally mixed-support square basis in higher dimensions. Any support-triangular construction retaining six directions on each binary coordinate plane fails.

Numerology: 72=2^3*3^2 is a genuine lattice index; 216=3*72 and 288=4*72 are complementary determinants, not merely appearances of related integers. The residue budgets name the three parity and two ternary defect coordinates. This is another example of the distinction between an abstract lattice basis and a basis made from physical observations.
