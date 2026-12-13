# An eighth-wedge color for Gilbreath, and the obstruction to disjoint full triangles

Normalize the row by x_i=(q_(i+1)−q_i)/2−1, starting at q_0=3, and write D for adjacent absolute differences. A cell (i,t) is orange if (D^t x)_i≥2. It depends on the integer input interval [i,i+t]. This uses the owner's perpendicular-diagonal picture, the [eighth-wedge / Collatz archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md), and the [odd multiplication-table sheets](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637).

## The four oriented orange colors, plus ties

At the last two steps of a cone take the actual three-parent strip (a,b,c) and set U=a−c, V=a+c−2b. Then
```
||a−b|−|b−c|| = min(|U|,|V|),
|a−b|+|b−c|   = max(|U|,|V|),
U V = (a−b)^2−(b−c)^2.
```
The identities follow by taking the sum and difference of a−b and c−b and sorting their absolute values. Folding (U,V) by independent sign changes and the swap is the literal dihedral eighth wedge. U/2 and V/2 are either both integers or both strict halves. The orange color records whether the shorter contrast is **outer** U or **centered** V, and its sign; record ties separately. Outer-short means b is outside the interval between a and c, centered-short means b is inside; degenerate endpoints can tie. Keeping height parity is optional and useful for the next seam. At (21,7) and (24,8) the actual strips are (0,1,4) and (4,1,0). Their contrast pairs are (−4,2) and (4,2): same centered limit and height 2, opposite outer sheets. Reflecting the parents swaps the outer sheet without touching the centered contrast.

Here is an arithmetic color read that does **not** require guessing a comparison sign. Put F(z)=z(z−1)(z+1). Binary safety after two steps is exactly F(U)F(V)=0. Over an odd prime q, a nonzero product is always a sound orange certificate. If 0≤a,b,c≤H, H≥2, the modular zero test is exact for all strips iff q≥2H+1.
* For the sufficient range, |U|≤H and |U|+|V|≤2H. If the strip is orange, |U|≥2 and therefore |V|≤2H−2. Neither contrast can be 0 or ±1 mod q.
* If q≤H+1, take a=q−1,b=c=0; both contrasts alias at −1. For H+1<q≤2H−1 take a=H,c=H−2,b=(2H−q−1)/2. This makes U=2,V=q−1, another orange alias.
* A bank of smaller distinct primes q≥5 can be fused without deciding signs. The integer P=binom(U+1,3)binom(V+1,3) has absolute value at most [H(H²−1)/6]^2. Indeed log(z(z−1)(z+1)) is concave for z>1, so at fixed sum of the absolute contrasts the product is greatest when balanced; maximum occurs at |U|=|V|=H, which is feasible. A prime product exceeding this ceiling is enough: if P vanishes at every such read it is actually zero. For q≥5 multiplication by 36 recovers the F-product read. This gives a sound exact certificate on a capped strip, not a uniform prime-gap height estimate.

The color makes the two ways to certify a cell binary explicit: either the outer contrast is short (no need to look at its middle parent once that contrast is known), or the centered contrast is short. Certifying orange requires both. This is the information a literal full-cone overlap graph cannot discard. For a proposed clean top cut after j, once its first crossing diagonal is verified binary, its only new tests occur at the right interface: for t≥1 require (D^t x)_(j+1)≤1+b_j(t), with b_j(t) the known parity of column j. All other crossing comparisons then have two binary parents. This gives the same exact contact colors 0,1,2,≥3 as the seam calculation in the thread.

## Strict outer boundary: the optimal profile is determined by component widths

The [overlap-hull construction](https://github.com/eliottcassidy2000/abstract-structures/commit/d0657bd0468eef6aa6adca9496fdc5f74d9390fb) groups orange input intervals by shared indices. Any disjoint cover by full input triangles must place each component inside a single tile. Thus one unbounded component rules out *every* such cover by finite triangles; otherwise the hulls [L_C,R_C] themselves give the minimal cover.

For a nondecreasing integer outer profile i>F(t), those hulls clear the boundary exactly when F(R_C−L_C)≤L_C−1. The pointwise largest possible profile, allowing +∞ when there are no wide enough components, is
```
F_*(t)=inf { L_C−1 : R_C−L_C≥t }.
```
Necessity comes from the apex of the forced hull and monotonicity of F; sufficiency holds for every ancestor inside that hull. Assuming no orange at column zero, an unbounded nondecreasing finite admissible profile exists exactly when all components are finite: the finitely many components starting before any fixed index then have a finite maximum width. Equivalently there are arbitrarily late clean top cuts. This is an infinite structural statement, not an extrapolation of a crop.

On the actual normalized prime input there is an overlap chain from index 85 through at least 387, so no literal disjoint cover clears any straight line i=st with s≥85/302. In particular it does not even clear the much weaker unit line i=t. A shorter certificate already reaches 171: use (i,t)
```
(85,4),(88,5),(93,2),(95,2),(97,12),(109,6),(113,6),
(119,10),(129,6),(135,11),(144,10),(154,7),(160,8),(168,3).
```
All these cells have height 2 except the (95,2) and (109,6) height-3 cells. Their intervals overlap consecutively, and the hull reaches depth 86 at column 85. Even allowing the boundary to touch would not save that unit-line cover. This does not say any of these orange cells independently violate the conjectured triple line; the obstruction is to *full* non-overlap tiling. An informative nonoverlapping variant would partition smaller proof supports or carry explicit port registers, not recolor the full triangles and hope intersections vanish.

## Knight and square-sum ports: what transfers literally

A knight's displacement (2,1) becomes (3,1) under the doubled diagonal change (x,y)↦(x+y,x−y); its eight usual orientations are one D4 orbit. Thus the two boundary hits are exactly 7 and 8 copies of one rotated knight direction. This is an identity of lattices, not a rule on prime gaps. The [knight ring ledger](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/chessboard_weave_20261006_knight_rings.py) suggests keeping seam crossings, not just occupied cells.

In the [square-sum endpoint atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/square_sum_ports_20261023/README.md), old contacts are similarly not interchangeable. In S_15 the unique unoriented Hamilton path has endpoints 8 and 9. At 16 the new vertex contacts only 9, and at 17 it contacts only 8. At 23 it contacts 2 and 13, with distinct square labels 25 and 36; at 24 the corresponding contacts are 1 and 12. A direct path enumeration gives 1,1,1,0,3,0 unoriented paths at n=15,16,17,21,23,24 respectively. Both 21↔7 and 24↔8 are connected at their indicated sizes (via 21,4,5,11,14,2,7 and 24,1,8), but these connections do not give Hamilton paths at sizes 21 or 24. Thus a legal local crossing is not a complete cover certificate. The exact transferable part is the marked port and its allowable phase, not the matching of individual integers across the two models.
