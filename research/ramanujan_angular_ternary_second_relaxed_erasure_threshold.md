# The second ternary digit distinguishes shallow and deep marks

Continue the [marked first-relaxed angular threshold](https://github.com/eliottcassidy2000/math/blob/86f8c2e5e9d91c3247a0a42e61409b12d4c114a5/research/ramanujan_angular_balanced_first_relaxed_erasure_distance.md). In the **transposed**, input-column-weighted convention, for the quadratic angular block of B=(Z/9)^2, write an ambiguity as 3u_C at an order-3 mark and u_C at an order-9 mark. These allowances are two digits earlier than the isolated-mark thresholds 27 and 9. A mark is called primitive if u_C is nonzero mod 3. The shortest possible support with any primitive mark has size **5**. With a primitive order-9 mark the exact minimum is **9**, even when order-3 marks may help. The first-relaxed threshold was 3 at either depth. Support here counts all nonzero coordinates, not only primitive ones; representatives mod 9 suffice.

## Block equations

Normalize by the reciprocal inverse as in the earlier note. The required condition is M u=0 mod 9. Let A be the elementary four-point angular matrix, x the vector of order-3 coordinates, and y_P the three child coordinates over parent P. Write s_P for the sum of y_P. In normalized projective charts the equations are
```
A s = 0 mod 9,
D_P y_P = −(A x)_P · (1,1,1) mod 9 for each P,
```
where D_P is the three-cycle difference operator, up to an overall sign. Indeed the lower-to-lower pairing is trivial; the two mixed blocks are pullbacks of the elementary chart. For two top-depth marks the pairing has order 3 exactly on distinct sibling children, where the Teichmüller values are ±1. Changes of consistent chart signs do not change support. Elementary reciprocity gives A²=±3 I with the alternating identification; its mod-3 columns have three nonzero entries, and any two columns are independent.

## Deep primitive mark: nine

If a cyclic difference is a constant t mod 9, then 3t=0 and the three entries of y_P are z,z+t,z+2t in cyclic order. Their sum is 3z mod 9, so s_P/3 mod 3 records exactly the common child digit; it is nonzero precisely in a primitive fiber. The first block equation forces this parent word into ker(A mod 3). Its minimum nonzero support is three: any two columns are independent, and the four-point rank is two. Each occupied primitive fiber has all three children primitive, giving at least nine marks. Attain nine with x=0 and constant y_P equal to the entries of a three-parent kernel word. This uses no shallow marks.

## Shallow primitive mark: five

The second equation requires A x=0 mod 3, so a primitive x uses at least three shallow coordinates. It cannot satisfy A x=0 mod 9; applying A would imply 3x=0 mod 9. Therefore some fiber has a nonzero constant difference. Its three entries are distinct mod 9, so at least two children there are nonzero. Total support is at least five. To attain it, fix a parent P and choose x so A x=3e_P, using x=±A e_P. This has exactly three primitive coordinates. At P choose a cyclic progression 0,3,6 ordered with the required difference and all other children zero. It has zero sum mod 9 and adds exactly two coordinates. This gives the five-mark witness.

The block split itself comes from the [balanced projective reduction tree](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md). The new distinction is between an isolated depth-dependent precision, a first relaxed digit with a depth-independent support distance, and a second relaxed digit with a difference between shallow and deep marks. This does not assert a Lean projective comparison.
