# Four consecutive positions fail at 27, but a skip read separates exactly the intrinsic packets

Consider the quadratic-character switching frame on the 28 points of P^1(F_27), and an order-13 element g of PSL2(F_27). The question is what can be read from a moving point and bare tournament signs on its successive orbit positions, rather than from a named coefficient table. The [four-consecutive-position A5 read](https://github.com/eliottcassidy2000/math/blob/985eaf916b4773c49b7ab0394ba7e0b22b15fd46/05-knowledge/results/a5-switching-frame-quadrilateral-splits-order-five.md) has an exact characteristic-three failure and a sharp repair.

## The intrinsic ceiling is two packets of three classes

A diagonal representative acts by x -> m x, with m a nontrivial square in F_27. The split torus has order 13. The eigenvalue ratio up to inversion identifies the six classes of order 13: conjugation preserves the eigenline pair and inverting the ratio is realized by a determinant-one exchange of the lines.

Coefficient Frobenius x -> x^3 preserves the switching frame, since applying it entrywise to the determinant does not change the quadratic character. But it sends m to m^3. Thus, with the points unlabelled and vertex signs free, even the *entire* switching board equipped with g cannot separate the classes in one Frobenius packet. For a torus generator theta the packets on exponents are the two cosets of H=<−1,3> of size six in (Z/13)^*. Each comprises three PSL2 classes. This obstruction is to an intrinsic read of the abstract marked action, not to a coefficient table tied to named field coordinates.

## The first four positions cannot tell the packets apart

Choose determinant-one lift G and temporary representatives G^j v of x_j=g^j x, with x moving. Put t=tr(G), D=det(v,Gv), and delta=chi(D). For time gaps 1,2,3 the arrow signs in increasing time order are delta times the characters of 1,t,t^2−1, by Cayley–Hamilton. Moreover t^2−1=m+m^(-1)+1=(m−1)^2/m in characteristic three, so its character is +1. None of the three entries vanishes. Every triangle on positions 0,1,2,3 therefore has the same ordered circulation sign −delta chi(t). These triangle signs determine a switching class (switch the signs at the non-anchor vertices to normalize all edges from the anchor). Both common signs occur for each g: a nonsquare dilation in diagonal coordinates commutes with g and negates all triangle signs. Thus not even the entire marked switching board on the first four moving positions distinguishes the two packets, and neither does any subreading on those positions.

## Four reads inside five time slots suffice

Use the ordered four-cycle on positions (0,1,2,4), skipping position 3. Its sign product is
```
chi(−t(t^3−2t)) = chi(2−t^2) = −chi(1+m^2).
```
The first equality uses gap signs of lengths 1,1,2,4; the other uses t^2=m+m^(-1)+2 and chi(−1)=−1, chi(m)=1. This bit is intrinsic and independent of x. In F_27 take theta^3−theta=1 (no F_3 root). The norm of theta is 1, so theta generates the order-13 subgroup. The quadratic character is the F_3 norm viewed as ±1. The norm of 1+theta is +1, since for p(X)=X^3−X−1 it is −p(−1). The norm of 1+theta^2 is −1: if i^2=−1 then p(i)p(−i)=(i−1)(−i−1)=2 in F_3. The exponent 2 is outside H. The bit −chi(1+m^2) therefore takes distinct values on the two cosets. This meets the intrinsic ceiling. The 4→5 here is a sharp observation horizon, not a claim about all coordinate-aware readers.

The same four-read schedule can be compared with the ordinary Paley mask on F_27: the cubic field chart reveals why taking a third power is invisible to intrinsic signs, whereas the index-two residue packet still survives. This does not identify the resulting orbit bit with a cyclic-bank correlation or with a cross-prime Frobenius mark.
