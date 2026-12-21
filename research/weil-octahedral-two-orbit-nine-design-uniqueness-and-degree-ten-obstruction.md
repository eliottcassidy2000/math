# Two 24-point rotation orbits give one nine-design up to reflection, and cannot give ten

Start with [Shannon's exact 48-point construction](https://github.com/eliottcassidy2000/math/blob/2586c15abd605f2e0491aa0ae4cf22cfd8b046d1/research/shannon-octahedral-paired-orbits-degree-nine-exact-design.md) and the [full-reflection seven-design classification](https://github.com/eliottcassidy2000/math/blob/14304922ff65bbd2e71dc3f2780415c139bbdda5/research/cauchy-cube-reflection-spherical-seven-design-four-minimizers.md). In fixed cube coordinates, among equal-weight unions of **two distinct 24-point proper-octahedral orbits**, the strength-nine design is unique up to reflection, and none has strength ten. This says nothing about designs of the same size not having this orbit form.

Put (P=x^2y^2+x^2z^2+y^2z^2), (R=x^2y^2z^2), (J=xyz(x^2-y^2)(y^2-z^2)(z^2-x^2)), and (delta=2/sqrt{525}). The even moments through degree eight fix the two orbit values (P_±=1/5±delta) and (R_-+R_+=S=2/105). Indeed the mean and second moment of P are 1/5 and 1/21, so the half-distance is δ. The cubic of squared coordinates is (X^3-X^2+PX-R); write its discriminant (D(P,R)=P^2-4P^3+(18P-4)R-27R^2). The squared chiral mark is (J^2=R D(P,R)).

## There is only one admissible cancellation

Write (u=R_-) and (F_P(v)=vD(P,v)). Cancellation requires (F_{P_-}(u)=F_{P_+}(S-u)). Every admissible u lies in ([0,3/2500)): on (0\le v\le S-3/2500=937/52500), (D(P_+,v)) is increasing and its largest possible value is still negative. Exact checks are
```
D(P+,937/52500) = −5636907/306250000 + (5533/26250)δ < 0,
D_v(P+,937/52500) = 18P+−4−54·937/52500 > 0,
```
where (87287/10^6<delta<87288/10^6) follows by squaring. Thus (R_+=S-u) must exceed that cap.

On this reduced interval (F'_{P_-}(u)) is decreasing and (F'_{P_+}(v)) is decreasing for (937/52500\le v\le S) (use (F''_P(v)=2(18P-4)-162v)). Their separate endpoint lower bounds are strictly positive:
```
F'_-(3/2500) = −70187/18750000 + (883/13125)δ > 0,
F'_+(S)      = −869/18375 + (302/525)δ > 0.
```
Therefore (F_-(u)-F_+(S-u)) increases strictly on the whole admissible interval. Shannon’s construction already gives one admissible interior zero, with both discriminants positive, so it is the only one. Neither orbit is achiral there. The only choices of signed moment are the two opposite assignments of chirality, interchanged by reflection of the entire bank.

## The degree-ten moment forces a nonreal orbit

At degree ten the invariant PR must also average correctly. The sphere moments give (E(PR)=1/385) (three copies of the (x^4y^4z^2) moment), so
```
(R+−R−)δ/2 = 1/385−1/525,
R+ = 1/105+δ/11 .
```
At this forced value the larger-P orbit’s cubic has discriminant
```
D(1/5+δ,1/105+δ/11) = 4096/2223375 − (128/5775)δ < 0.
```
Thus the squared coordinates cannot all be real; the obstruction does not even need the ninth-degree chirality constraint.

This is a sharp instance of the archive's distinction between [variance repair and signed pair data](https://github.com/eliottcassidy2000/math/blob/7b5370be5d524171fa88cdcfa1bd220762e4b29a/research/weil-paper-digest-sierpinski-seams-moore-and-observers.md). The [Petersen triple determinant](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md) distinguishes an orientation choice after pair data are retained. Here the signed degree-nine test selects the unique admissible pair, while an *even* degree-ten test rules out the entire two-orbit family. The [cross-polytope moment stability](https://github.com/eliottcassidy2000/math/blob/0a269c9509884cf65624ceea0d3ffe407285b6da/research/erdos-cross-polytope-fourth-moment-sharp-stability.md) concerns a different ambient sphere and weighted shell, so its constants do not transfer.
