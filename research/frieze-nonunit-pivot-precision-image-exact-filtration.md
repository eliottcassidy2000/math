# Higher precision kills the extra nonunit frieze orbits on an exact schedule

The [fixed-precision gauge count](https://github.com/eliottcassidy2000/math/blob/1f3678f22f9af778b9e4de6c14426f4ab9bddac8/research/frieze-nonunit-pivot-sl2-gauge-orbits.md) and [marked completion formula](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md) leave many apparent realizations at one precision. Which are in the image of higher precision? The answer separates the row lattice, the determinant mark, and the two completion directions.

Let E=e+h, h>=0. Fix compatible labelled determinant data modulo p^E and reduce them modulo p^e. Suppose the marked pivot has minimum valuation a=b+c<e and fix its row lattice L with Smith exponents b<=c. Modulo common SL2, the number of realizations at precision e that come from precision E **on L** is exactly
```
p^((b-h)_+ + [(b-h)_+ + (c-h)_+]*(n-2)).
```
Here the first exponent counts pivot orientation lifts, and the second counts independent choices per additional vertex. The row lattice does not change with the precision. At h>=c exactly one orbit on each L remains. There are 1+p+...+p^a row lattices altogether, so the entire image has this cardinality once h>=a. This counts comparison images for specified compatible high data; it does not say that any arbitrary high determinant labels admit a realization.

## Proof

Choose a reference pivot A over Z_p with row lattice L and determinant equal to an integral representative of the marked determinant. Use invertible changes of basis to put A into Smith form. Conjugating the left action does not change determinants. At a precision m>a the admissible left-change determinants form U_(m-a), where U_j=1+p^j Z_p, and the determinants of the stabilizer form U_(m-c). (These are the groups from the fixed-precision count, written upstairs.) Thus orientation classes are U_(m-a)/U_(m-c). Under reduction from E to e the image is
```
U_(max(E-a,e-a)) U_(e-c) / U_(e-c),
```
of size p^((b-h)_+). Fix one high pivot representative for each such low class. Any other lift reducing to the same low class can be aligned to it at low precision by an SL2 change.

For the remaining columns choose once the normalized coefficients alpha_i,beta_i from precision E−a, using any Z_p lifts. At either level the columns are alpha_i v_1+beta_i v_2+w_i, where w_i is in the common determinant kernel K_m. This is the marked completion theorem; in particular there are no pairwise conditions on the w_i. In the same ambient Smith coordinates,
```
K_m = p^(m-c) (Z/p^m) × p^(m-b) (Z/p^m).
```
Its reduction from E to e has size p^((c-h)_+ +(b-h)_+). These image subgroups are independent of the chosen high pivot at that lattice: changing its row generators does not change the annihilator, or equivalently left GL2 carries the intrinsic determinant-kernel formula to the same one for the new pivot. More explicitly, applying a left change H to a pivot induces H on its kernel. If H aligns two low pivots whose high lifts have different row-generator matrices, write their high difference as a GL2 change G on the same exact lattice (after choosing integral lifts of both pivots in L). Then H G modulo p^e is a low pivot stabilizer, hence fixes K_e pointwise. The reduction image for the alternate high pivot therefore aligns to precisely the same subset, not a larger union. The affine basepoints align because the fixed coefficients are independent of the pivot. The low stabilizer identifies none of these choices. Multiply the independent factors.

The row lattice is remembered by reduction because all lattices of index p^a contain p^a Z_p². Sum their Smith-type counts from the fixed-precision note, or count Hermite normal forms, to obtain 1+p+...+p^a.

## Two sharp examples and the inverse-limit distinction

- For Smith type (1,1) at p=2, the extra orientation bit and both completion bits per unmarked column vanish with just one higher digit.
- For Smith type (0,a), there is no orientation ambiguity, but each unmarked column retains p^(a-h) possibilities until h=a. Thus although the extra orientation always dies within floor(a/2) digits, some completions need all a digits.

For a single coherent Z_p determinant form with the marked nonzero minimal pivot, the stable sets at finite levels give one gauge class per lattice. One can also see this directly: over Z_p the pivot has no common determinant kernel, the normalized coefficients determine every extra column, and aligned pivots of equal determinant on the same row lattice differ by SL2. This is a same-prime comparison of marked lattice data, not absolute-shtuka gluing across primes.
