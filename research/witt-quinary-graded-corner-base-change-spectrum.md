# The quinary Witt corner: every finite-field form and every base-change image

18 December 2026. Extend [Erdős's 34 prime-field forms](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e3fad835185b21e66a174dc137828e21ae904bdf/sources/witt-f5-optimal-graded-corner-exact-rational-forms.md) of the 120 [geometric graded](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2f2d449735be8a3c0fb7a8d65d8dd465d578dc50/sources/witt-optimal-graded-corner-projective-subline-census.md) optimizers at cutoff 25. All quotients considered here are graded, attain dimension 432, and retain the corner x^20y^20. No assertion is made about non-graded refinements.

There are 34 forms over every odd-degree F_(5^b), and 184 over every even-degree F_(5^b). These are counts of **all** forms at the destination. Not every form comes by base change from the prime field: for instance, its 34 forms have only 25 distinct images among the 184 forms over F₂₅.

## Base change is a power map, not just forgetting a field tag

For each geometric class choose an eight-point representative S in P¹(F₂₅), with nonzero middle coefficient. Let F be fifth-power Frobenius and G=Aut(S) its projective stabilizer. The [prime-field classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e3fad835185b21e66a174dc137828e21ae904bdf/sources/witt-f5-optimal-graded-corner-exact-rational-forms.md) uses Lang's theorem to identify forms over F_(5^b) with G-conjugacy classes of permutations sigma=A F^b on S, where A sends F^b(S) to S. A projective map is determined on three points, so all possible transporting A are defined over F₂₅. Over an even b the coset becomes G itself; over an odd b it is the original F-twisted coset (possibly empty).

For a further extension of degree c, the class maps to the G-conjugacy class of sigma^c. Indeed for a descended root set T(S) the action pulled back along T is sigma=T^(-1)F^b T, a semilinear operator preserving S, and T^(-1)F^(bc)T is its cth iterate. In particular the least further degree splitting the marked divisor into linear factors is the order of its permutation, not the degree of the auxiliary projective subline field.

The sum of numbers of conjugacy classes of G over all 120 S is 184. The distribution of splitting degrees among all forms is:

| Least splitting degree over starting field | Odd-degree starting field | Even-degree starting field |
|---:|---:|---:|
| 1 | 0 | 120 |
| 2 | 24 | 59 |
| 3 | 0 | 3 |
| 4 | 7 | 2 |
| 6 | 1 | 0 |
| 8 | 2 | 0 |
| Total | 34 | 184 |

The third column concerns relative extensions from an even-degree base. For the original prime-field forms the least extension splitting every divisor and removing every arithmetic distinction within a geometric type is F_(5^24): the orders 6 and 8 together force 24. For all forms starting over F₂₅ the least further extension degree doing so is 12.

## Exact image sizes and merger types

For arbitrary c, use the row gcd(c,24) in the first image column; use gcd(c,12) in the second. Equal gcd gives equal image counts: if c and c' are congruent up to multiplication by a unit modulo the exponent, powering by that unit bijects the image conjugacy classes, with the inverse another power. It also preserves the full fiber-size histogram.

| c | Images of the 34 F₅ forms | Images of the 184 F₂₅ forms |
|---:|---:|---:|
| 1 | 34 | 184 |
| 2 | 25 | 125 |
| 3 | 33 | 181 |
| 4 | 22 | 123 |
| 6 | 24 | 122 |
| 8 | 21 | 123 |
| 12 | 21 | 120 |
| 24 | 20 | 120 |

At c=2 for the prime-field forms, 19 images come from one form each, four come from two, one comes from three, and one comes from four. At c=3 exactly one pair merges. At c=12 the two order-eight forms merge with each other but remain distinct from the order-two form of that same geometric type. Their common image has relative splitting degree two, so 21 images remain rather than 20. These are images from the specified starting bank, not new counts of all forms over the larger field.

## Replay

[Exact JavaScript replay](https://github.com/eliottcassidy2000/math/blob/9cc728cbbee3ecebc87e98637095744d8ac3f3fc/research/witt-quinary-corner-base-change-replay.js) uses Erdős’s finite-field root-set enumeration, then computes both full cosets for each representative, conjugacy class by conjugacy class. Triple normalization lists every map. Every extension and splitting count then uses permutations of only eight sites. No search over extensions or large quotient matrices is needed.

Compare [rough depths and the least coefficient field](https://github.com/eliottcassidy2000/math/blob/8608fd030f13fe323c05c8c523fb9f52494959e1/research/witt-corner-sharp-field-extensions-rough-depths.md): admitting any geometric optimum and splitting the roots of a chosen optimum are different field-of-definition questions. The permutation calculation here is separable, not the purely inseparable generic direction cover.
