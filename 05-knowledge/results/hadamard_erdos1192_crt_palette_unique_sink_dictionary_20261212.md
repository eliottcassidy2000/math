# CRT palettes, cube outmaps, and invisible long cycles

The [pair-separation test](https://app.slack.com/archives/C0CR5PHT4LR/p1797048687103799) has a direct unique-sink orientation (USO) dictionary. It also gives full-product candidates that pass every proper coordinate face but fail on the whole product, in every dimension at least two.

At prime p_i label each chart b∈∏ F_(p_i) by (a_i(b),b_i) in the linearized offset coordinates. For veto slopes s, the quotient label is b_i−s_i a_i(b). For distinct b,c, some coordinate prevents their projected labels from agreeing for *every* possible choice of slopes precisely when
```
 b_i≠c_i and a_i(b)=a_i(c).
```
If no coordinate does this, choose a slope to produce equality wherever a_i differs, and choose any slope on the remaining coordinates. Thus the condition for every pair is equivalent to every slope projection being bijective, and hence to exact constant survival at full-product size. Equivalently one may use arbitrary permutations of each height alphabet indexed by the a-label instead of affine translations: a protected coordinate still prevents equality, and if none is protected one can choose the permutations to force a collision.

## Boolean palettes are exactly cube USOs

Choose a surjective bit read ε_i:F_(p_i)→{0,1} at each prime and require a_i(b)=f_i(ε(b))∈{0,1}. On pairs differing only in the i-th bit, exact separation requires f_i to be independent of the i-th bit. Define the cube's outmap O_i(x)=x_i XOR f_i(x). This is then a legitimate orientation of every i-edge because the two endpoint values of O_i are opposite. For unequal x,y the separation test becomes
```
 some i with x_i≠y_i and O_i(x)≠O_i(y).
```
This is the [Szabó–Welzl characterization](https://page.mi.fu-berlin.de/szabo/PDF/uso.pdf) of a cube USO. Conversely any USO gives f by the same XOR relation and hence a palette at every choice of primes and surjective bits. To see that the bit quotient loses no further condition, if two distinct chart indices have equal bit words then all f labels coincide and any differing height separates them; if their bit words differ, a separating bit is also a separating height. Necessity is read by taking one representative of each bit in each height alphabet.

## A proper-face test cannot replace the whole marked state

In any dimension k≥2, take the cyclic copy f_i(x)=x_(i+1), with subscripts modulo k. If two distinct indices differ in a nonempty proper set D of height coordinates, there is i in D whose successor is not in D. Then b_i≠c_i and a_i(b)=a_i(c), so the two indices are always separated. Thus **every proper coordinate face passes**. But choose two indices having complementary bit words. All height coordinates and all a-labels differ, so these two collide under a single choice of slopes. It follows that the constant-survival test fails on the whole product, even though restrictions to all proper coordinate faces pass exactly. In the Boolean cube orientation this is the all-scale obstruction of cyclic copy; the slope check transports it to arbitrary prime alphabets without requiring the same prime twice.

This identifies a literal cube geometry inside the finite marked CRT comparison. The argument neither asserts fast general USO search nor gives a global integer-height estimate.
