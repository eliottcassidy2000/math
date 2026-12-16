# Exact precision images and fiber sizes for the Beal nodes

The [Beal node-tube calculation](https://github.com/eliottcassidy2000/math/blob/f5ece6726b7dd03cecca1a6d7cc46b3fc44ea873/research/beal-octal-node-thickening-and-aliquot-marks.md) gives the sizes of the tubes at each odd prime separately. The [Witt precision image](https://github.com/eliottcassidy2000/math/blob/d1d33e09f17fadc0f933b26aeb62b05fb79a9a95/research/rh-witt-precision-images-and-divided-ghost-obstructions.md) suggests comparing actual reduction maps instead. The Beal answer is also a literal dilation after removing the stable locus, although it dilates node coordinates rather than tap degrees.

Write T_e for a node tube over Z/p^e, and use its compatible local coordinates in every precision. In the split case T_e consists of x,y divisible by p with xy=0 modulo p^e. The stable locus A_e is the union of the axes, size 2p^(e−1)−1. In the nonsplit case the equation is the anisotropic norm x²+y²=0, and A_e is only the origin; that origin is an indefinitely lifting singular report, not a point of the normalization.

## Image through r additional digits

If 0≤r<e, the image of T_(e+r) in T_e is the disjoint union
```
A_e  ⊔  p^r (T_(e−r) \ A_(e−r)).
```
For r≥e only A_e survives. In fact the finite-only part already vanishes at r=e−1. In the split case both coordinates of an off-axis residue are nonzero and have valuations i,j<e, which are invariant under lifting. A lift exists iff i+j≥e+r. This forces each ≥r+1, and dividing by p^r produces exactly the product-zero test at modulus p^(e−r), with both coordinates still nonzero there. In the nonsplit case, replace the sum of depths by twice their minimum; the identical division argument applies. Conversely any surviving pattern has the lift detected by those valuations.

Thus for m=e−r≥1 the split image has size
```
2p^(e−1)−1  +  1+p^(m−1)[(m−1)(p−1)−1],
```
while the nonsplit image always has size p^[2 max(0,e−ceil((e+r)/2))]. For example at e=2 both tube sizes are p², but only 2p−1 split reports and one nonsplit report lift one digit. At fixed r as e grows the split survival fraction tends to p^−r. For the nonsplit tube the parity effect is exact when e≥r: p^−r for even r, p^−(r+1) for odd r with even e, and p^−(r−1) for odd r with odd e. In particular at odd e every nonsplit report makes it through one further digit, without gaining an extra branch.

## Fiber sizes and a second distinction

For a split surviving residue not equal to the origin, set g to the smaller of its two valuations, using infinity for a zero coordinate. It has exactly p^(r+min(r,g)) lifts. If both coordinates are nonzero, survival implies r≤e−2. In the lifted product, the quadratic correction is divisible by p^(2e), so the condition on the two extra-digit coordinates is a single linear congruence with ideal of coefficients p^g; its kernel has the stated size. If just one coordinate is zero, the other's valuation is fixed and counting allowable depths of the zero lift gives the same formula for any r. For the split origin all p^(2r) lift when r≤e; when r>e the count is p^(e+r)[1+(r−e)(1−1/p)]. After factoring p^e from both coordinates this counts all products zero modulo p^(r−e) without the additional node-depth condition. A nonsplit surviving nonzero residue always has p^(2r) lifts (its minimum depth stays fixed); the origin has p^[2 min(r,floor((e+r)/2))] lifts.

Enumerating local coordinate pairs at p=3,5,7, e≤3,r≤2 and p^(e+r)≤1300 checked 1,278 image fibers (using the actual nonsplit chart only at 3 and 7). Smooth points of the global report curve have p^r lifts; CRT combines the complete local tables. These exact images are about finite report arithmetic, not the comparison of height theorems or an interchangeable Witt group law.
