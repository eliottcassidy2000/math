# One quadrilateral recovers the two order-five classes on the A5 switching frame

The [sharp 12-vertex frame](https://github.com/eliottcassidy2000/math/commit/32d83987990be57eb4816d2ae17ea1a70977bb2a) distinguishes orders but its fixed-point iterates do not distinguish the two 5-cycle classes. The [signed two-cycle return](https://github.com/eliottcassidy2000/translations/commit/caedb52b3a1611dd8c2815af2fdca92a2ce38a55) separates orders two and three. Here a single switching-invariant quadrilateral read recovers the remaining class bit. In contrast, [all natural cyclic-order registers on five letters](cyclic-order-frobenius-register-square-class-split.md) lose it even when their split orbits are read separately.

Write A_uv for the skew tournament sign on P^1(F_11) from the quadratic character chi(det(v_u,v_v)). Put T(a,x,y)=A_ax A_xy A_ya. For a projective element g of order five, choose either fixed point a and any nonfixed x. The bit is
```
B(g) = T(a,x,gx) T(a,x,g^2 x)
     = A_(a,g^2 x) A_(g^2 x,x) A_(x,gx) A_(gx,a).
```
The four marks are distinct. Every vertex sign occurs twice, so this uses no frame representative or lift and needs only the arrows in the same marked switching board. The iterated labels come from following a known permutation, not querying a second prime.

## Evaluation and minimality in the local chart

A determinant-one projective change of coordinates sends the two fixed points to infinity and zero, with a sent to infinity. After that g(x)=m x, where m is the eigenvalue ratio, and the nonfixed marks are the nonzero finite coordinates. In these coordinates T(infinity,x,y)=chi(y-x); hence B=chi((m-1)(m^2-1)x^2)=chi(1+m). This is unchanged on replacing m by m^(-1) since m is a square. Thus B is independent of both choices a,x. The argument works for every split determinant-one projective element of order >2 over an odd field of size 3 modulo 4.

Over F_11 the four order-five multipliers are 3,4,5,9. The inverse pairs {3,4} and {5,9} have B=+1 and -1, respectively. They are attained by g and g^2, and are the two order-five conjugacy classes of A5 since the eigenvalue ratio up to inversion is conjugacy invariant. Equivalently the squared trace of any determinant-one lift is 9 for B=+1, 5 for B=-1. Direct enumeration using the frame generators confirms the bit on every one of the 24 order-five elements, for both fixed points and every nonfixed point (480 readings).

In this local, unlabelled switching chart four vertices are necessary for a choice-independent read of the induced board. In diagonal coordinates, dilation by a nonsquare centralizes g and fixes both eigenpoints individually. A projective linear transformation with nonsquare determinant negates all triangle products, since the changes of representatives cancel. Thus every admissible marked triangle can be replaced by a triangle with the same relations under g (including the same marks being fixed), with opposite switching sign. Three-vertex switching boards have no invariant besides that sign; two vertices have none. This lower bound is for a single induced-board read, not for an external coordinate read or extra transported signs.

Together with the signed two-cycle return and the fixed count, this gives the full five-class A5 register. The distinction is geometric: closed even reads keep a relative phase while even after splitting the ordinary cyclic-order counts on five letters average out that phase. No additional Dedekind or Artin zero estimate follows from the class recovery.

## No fixed point is needed: four consecutive moving marks

Take a point x with orbit length at least four and write x_j=g^j x. There is a second, simpler read:
```
A_(x_0,x_1) A_(x_1,x_2) A_(x_2,x_3) A_(x_3,x_0) = chi(1 - tr(G)^2).
```
Here G is any determinant-one lift, but the *read* does not use G. To prove this, temporarily choose exact representatives G^j v for the four points. If D=det(v,Gv), each of the first three determinants is D. The last is -det(v,G^3 v)=(1-tr(G)^2)D by Cayley–Hamilton, so the D factors disappear. This works over every projective Paley frame of odd order q=3 mod 4, split or nonsplit, for any orbit with four distinct marks. On the two A5 order-five classes it returns exactly the same signs as the fixed-point version, since 1−9=3 and 1−5=7 in F_11. Thus a single moving point and its next three positions replace the fixed-point anchor. Neither the frame's pair-orbital labels nor a chosen eigencoordinate are required.
