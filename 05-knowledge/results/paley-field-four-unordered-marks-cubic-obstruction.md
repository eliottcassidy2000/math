# An unordered four-set suffices for Paley field marking, except for a cubic cross-ratio obstruction

Four individually marked field points can recover all inner classes of the projective Paley switching board, and [two unordered duads suffice](https://github.com/eliottcassidy2000/translations/commit/8185fb556ce04088d3cd5ea6d13cb933b7f70535). We can usually forget even the pairing. In F_27 precisely six of the 24 generating cross ratios genuinely need the pairing or comparable extra ordering information.

Let q=p^r be 3 mod 4 with r>1. Mark only a set of four projective points. Temporarily normalize them to (infinity,0,1,lambda). By the [projective Paley automorphism theorem used in the marking result](https://github.com/eliottcassidy2000/math/commit/8821bae6f1428c2dea6e3e52dba1dff0eb9d16b5) the permitted switching automorphisms are PSL2(F_q) extended by the field Galois group; PGL normalization preserves this subgroup. A residual nontrivial field part moves some inner class, whereas inner projective moves do not.

## Exact criterion

If lambda is not a field generator, a nonidentity field map fixes the four coordinates individually, so the marker fails. For a generating lambda, the marker fails **if and only if** r is divisible by three and
```
lambda^(p^(r/3)) = 1/(1−lambda)   or   (lambda−1)/lambda .
```

Reordering the four points gives the six anharmonic transformations, an S3 whose kernel on the point permutations is the Klein four group. The six images are distinct for a field generator in this setting: exceptional fixed points of a nontrivial anharmonic map solve a polynomial of degree at most two, while the extension degree is odd and greater than one. The field maps whose images of lambda occur among these six form a subgroup: field maps commute with each anharmonic transformation. The subgroup injects into S3 (up to order of composition) because lambda generates. It has odd order, so only order three can cause failure. This proves necessity, and identifies the two 3-cycle maps in the displayed condition.

For sufficiency, suppose the generator sigma of the order-three Galois subgroup gives one of these two anharmonic maps. Realize the corresponding reordering by a 3-cycle on the four points (each 3-cycle in the anharmonic S3 has such a lift). The unique semilinear map with field part sigma and that reordering on the first three points has the same reordering on the fourth by the cross-ratio identity. Its cube has trivial field part and fixes three points, so it is the identity. The determinant squareclass of the projective-linear part is a homomorphism on semilinear maps, since field automorphisms preserve squares. This order-three lift therefore has square determinant. It belongs to the switching group, not just the larger semilinear projective group, and its nontrivial field part really fuses inner classes.

## Existence and the exact count at 27

When three does not divide r, every generating lambda works. For any r, the number of elements in proper subfields is at most the sum of p^j for 1<=j<=floor(r/3), since every proper degree divides the odd number r. When three divides r, putting m=p^(r/3), each displayed obstruction has at most m+1 solutions by clearing its denominator. These discarded counts, plus 0 and 1, total strictly less than q (already for p=3,r=3). Thus four points always suffice with no extra address information, provided the set is suitably chosen. Three can never suffice, even with individual names.

At 27, each twisted equation has exactly four solutions. For lambda^3=1/(1−lambda), the polynomial is
```
X^4−X^3+1 = (X+1)(X^3+X^2−X+1)    over F_3.
```
The cubic has no prime-field root, hence contributes three generators. Inversion exchanges the two twisted equations; their only common solution is −1, fixed by the order-three anharmonic maps. Thus six of the 24 generators fail as an unpaired set and the other 18 work. Equivalently, of the four PGL2-equivalence types of four-sets with generating cross ratio, exactly one needs the matching. The matching matters precisely because its possible cross ratios are only lambda and its inverse: it removes the order-three reordering that competed with the field Frobenius.

This class marking is a finite geometric statement; it proves no prime cancellation and does not identify charts at different characteristics.

## Exact minimum address on a bad shape, and actual switching orbit counts at 27

On a bad generating four-set the setwise switching stabilizer induces exactly A4 on the four points. To see this, first take the PGL kernel of the cross-ratio action, the Klein four. A semilinear lift of the order-three obstruction cyclically permutes its three nontrivial elements by conjugation. Their determinant squareclasses are therefore equal, since field automorphisms preserve squares. Their product is +1, so all three are in PSL2. Thus the whole Klein four and the order-three lift act on the marks, generating A4. Conversely only the Klein four and the two order-three anharmonic maps are allowed, so there are no more, and the action on the four labels is faithful because lambda generates.

The field part on this stabilizer is its quotient A4/V4=C3. For any equivariant extra mark on the four points, the chosen mark removes field fusion exactly when its stabilizer in A4 is contained in V4. Its A4 orbit must then have size at least three, and the three unordered pairings attain that bound. Marking a single distinguished corner does **not** suffice: its A4 stabilizer has order three. Marking just an orientation of the whole four-set also fails: A4 preserves both orientations. This is a lower bound on distinguishable mark states in an equivariant scheme, not a statement about externally named coordinates.

There is also a distinction between PGL shape and switching orbit. The PGL Klein four for a generating lambda is all square exactly when chi(lambda)=−1 and chi(lambda−1)=+1: use the generators x -> lambda/x and x -> (x−lambda)/(x−1), with determinants −lambda and lambda−1. Over F_q, q=3 mod 4, exactly (q+1)/4 values other than 0,1 pass this test. Expand the indicator (1−chi(x))(1+chi(x−1))/4; the two linear sums on the punctured field are −1,+1, and the quadratic sum of chi(x(x−1)) is −1 (count points on (2x−1)^2−(2y)^2=1). At 27 all seven such values are the six bad generators and the nongenerator −1. Hence each good PGL shape is one PSL2 orbit, while the bad shape divides in two PSL2 orbits. Field Frobenius fixes both bad sheets separately, since on one sheet it can be compensated by a square projectivity and it preserves the squareclass of any projectivity moving to the other. Thus there are five PSL2 orbits before quotienting by the field action, three good and two bad. Frobenius cycles the three good PGL shapes: a fixed shape would be a cross-ratio obstruction by the exact criterion. Each good PGL shape is already one PSL2 orbit. It follows that the generating four-sets have **three** orbits for the full switching group at 27: one good orbit and two bad ones.
