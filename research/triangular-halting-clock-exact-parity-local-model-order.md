# Exact finite local-model orders for the triangular halting clock

Continue [the cubic local-model law](https://github.com/eliottcassidy2000/math/blob/1c30b9cbfd748df955f61480d1f989291fa17fe0/research/triangular-halting-clock-sharp-local-finite-model-growth.md) and [Euler's balanced pure-translation seam](https://github.com/eliottcassidy2000/math/blob/cdfe4607f02919276f6b2924a9d714385f6decdb/research/euler-triangular-local-model-exact-balanced-pure-translation-seam.md). For all sufficiently large relation depths L, the minimum finite marked model order for the nonhalting seed is exactly
```
L even:  (3/2)(L−5) [3(L−4)²+4];
L odd:   (3/2)(L−3) [3(L−6)²+9].
```
The optimal dihedral period m and Eisenstein minimum h differ. The minimizing ideal is slightly **unbalanced**, with |h−2y|=2 for even L and 3 for odd L, where a generator is h+yζ. The change buys extra pure-translation depth before it costs a larger lattice span.

## Localize the possible optimizer

For L large, every model is a quotient of H=D∞×(Z[ζ]⋊C₃) and splits as a product, by the finite presentation and disjoint centers argument of the cubic law. Its order is 6m·N(I). Write I=(h+yζ) after rotating by a unit to a side of the regular hexagonal norm ball, where 0≤y≤h and h is its shortest nonzero hexagonal norm. Then
```
N(I) = (3h²+(h−2y)²)/4.
```
The bounds from the cubic law imply m≥L−5, h≥L−6, and give a candidate of order (9/2)L³+O(L²). Comparing factors proves any minimizing model has m=L+O(1), h=L+O(1), and |h−2y|=O(√L). Thus y and h−y both grow like L/2. Every vector in the ideal not a unit multiple of its generator has hexagonal norm at least (3/2)h, since a nonunit multiplier has Euclidean length ≥√3, and a vector of hexagonal length h has Euclidean length ≥(√3/2)h. Such a vector cannot occur in a word of length ≤L here.

## Exact short mixed relations near this window

Let d be the true dihedral translation. The cumulative signed b exponent must be 0 mod 6 for a new relation. If a word uses at least six b-letters, it cannot beat the pure-rotation length m+6 when d≠0. When d=0 and its true triangular translation is nonzero in I, the number of a-letters is even by the dihedral parity. The optimum in this category is 2⌈h/2⌉+6: take one six-step Jordan walk and distribute lattice steps of each direction across the two parity positions to cancel the dihedral signs. A single lattice unit step may be split into two other signed unit steps if a parity correction is needed.

With no b-letters both translations are the same signed power of a, and no rotated ideal generator in the localized window lies in an integer direction. With two b-letters, there are at most two adjacent signed levels. Representing the generator in the three possible two-direction frames gives absolute dihedral coordinates h−y, y, h and respective a-costs h+y, 2h−y, h. This follows by taking coordinates (h,y,0), (0,y−h,−h), or (h−y,0,−y) in (1,ζ,ζ²), then subtracting the two signed totals. Near the window only d=±h can be a nonzero multiple of m in length ≤L. So the two-b shortcut occurs exactly when m=h and costs h+2. No such representation has d=0.

With four b-letters a new case must visit exactly three consecutive levels of the b-walk; the other cases reduce to the two-level test. Up to a common sign the middle level contributes negatively to d, and the two others positively. Write the lattice coefficients as (h+s,y+s,s), so for a chosen middle coefficient a_i among h,y,0 the dihedral coordinate is (h+y−2a_i)+s, up to overall sign. The a-cost is
```
F(s)=|h+s|+|y+s|+|s|.
```
For d=0 the middle choice y gives s=y−h, and F(s)=h+|h−2y|. The other choices put s outside [−h,0] and cost at least 2h. For |d|=m, the middle choices h and 0 respectively give s=−y±(h−m), at cost h+|m−h|; all the other choices have s outside [−h,0] by a positive fraction of h and cost more in the localized window. A larger multiple of m cannot fit because every a-letter costs one. The four-step out-and-back walk realizes each chosen middle level, with all coefficients independently placed at their designated levels. Multiplying the lattice vector by a unit just rotates its three coefficient positions or changes their signs, so it does not create a cheaper case.

Consequently the exact constraints relevant at relation depth L in the minimizing window are
```
m+6 > L,                         2ceil(h/2)+6 > L,
h+|h−2y|+4 > L,                  h+|m−h|+4 > L,
h+2 > L if m=h.
```
They are also sufficient: all b-walk lengths and all possibly short ideal vectors have been covered. Pure rotation length m+6 was proved in the earlier marked seam note.

## Optimize the two integer rails

Put a=L−m, b=L−h. The first two inequalities give a≤5 and b≤6 if L is odd, b≤5 if L is even. If a≤b, the mixed four-step test forces a≤3. If a>b, it forces 2b≤a+3, in particular b≤4. The negative quadratic coefficient in the order is proportional to a+2b; more exactly the ideal's imbalance adds the nonnegative term (3/2)m(h−2y)² and can be chosen bounded for the candidates below. Any smaller value of a+2b loses for all sufficiently large L, even if that competing imbalance costs nothing.

- Odd L: the unique maximum a+2b=15 is (a,b)=(3,6). Then h is odd, and the smallest imbalance satisfying the pure four-step test is 3.
- Even L: the only maxima a+2b=13 are (a,b)=(3,5) and (5,4). Their least imbalances are respectively 3 and 2. After taking out the common 3/2 factor, the former costs 3L³−39L²+174L−252, and the latter 3L³−39L²+172L−260. The latter wins.

All these candidate generators exist, since h and the listed imbalances have the same parity; the displayed constraints verify their admissibility. This proves the exact eventual laws. The result is about relation-depth models of the nonhalting branch, not a new halting reduction. The marked CRT frame is what makes the lattice and clock costs compete; the balanced Ferrers side is shifted by one small carry, and the shared budget is decided by the four-step staircase rather than by the two separate minima.
