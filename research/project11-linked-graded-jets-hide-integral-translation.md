# Every linked grade can agree while the integral z-action differs

[Euler's quotient chain](https://github.com/eliottcassidy2000/math/blob/f07eb9a723c5b43e3b8a03ada74d07c6561988da/research/euler-project11-jet-graded-link-maps.md) keeps the z-action on each p-grade and the maps induced by p between the grades. Are those data sufficient for an integral jet? No, even for a two-site presentation. The separation holds with identical named quotient maps through every sufficiently long jet, and has a sharp threshold.

Fix integers d>e≥1, c=p^e, S=Z_p[z]/z^q and f=S/pS. Compare
```
A_h = [[p^d,h],[0,p^d]],   M_h=coker_S A_h,   h=z or z+c.
```
For every q with eq≥d the modules have identical marked graded diagrams of z-actions linked by p. For both h, the quotient representing the j-th grade on f² is
```
0≤j<d:    f²/( zf × 0 ),
d≤j<2d:   f²/( f × ker(z:f→f) ).
```
All successive links are the natural quotient on these named coordinates. Still the modules are never isomorphic as S-modules: the further quotient by z is (Z/p^d)^2 in the first case and Z/p^e ⊕ Z/p^(2d−e) in the second. In particular knowing all linked diagrams for all q beyond the threshold does not recover the integral module.

## Direct computation in one marked frame

For h=z+c a lift of the generator z^(q−1) of ker(z:f→f) is
```
w=z^(q−1)−c z^(q−2)+⋯+ (−c)^(q−1),
     h w=(−1)^(q−1)c^q.
```
For h=z use w=z^(q−1), with output zero. For both h, the elements h,hz,…,hz^(q−2),1 are an integral basis of S: order by degree and use their unit leading coefficients. The domain also has basis 1,z,…,z^(q−2),w by the same argument. Thus if h y lies in p^j S, its divided residue lies in zf whenever j<eq (and for all j for c=0). At eq≥d, every mod-p kernel vector has a lift with h y divisible by p^d.

The j-th grade is the quotient of f² by the set of residues of v with
```
p^j v ≡ A_h y (mod p^(j+1) S²).
```
For j<d the target's second coordinate is zero, and the first divided image is exactly zf by the two bases. For d≤j<2d the second equation says y_2≡p^(j−d)v_2 mod p^(j−d+1). Reducing the first equation modulo p^(j−d+1), the term p^d y_1 vanishes and leaves z v_2=0. Conversely pick a lift of v_2 with h times that lift in p^dS, take y_2=p^(j−d) times this lift, and select y_1 to realize any first residue. This yields the asserted quotient. Since p acts by reusing the same original residue representative at the next level, the links agree as stated.

## Sharpness and the omitted datum

Viewed just as a Z_p-linear map, multiplication by h has the two bases above giving diagonal entries 1 repeated q−1 times and last entry ±c^q (or zero for h=z). A left-right diagonalization of this off-diagonal block preserves both diagonal blocks p^d I by the inverse compensating changes on the other block coordinates. Then q−1 copies of the unit-link two-site block each give one p^(2d) factor; the last gives two factors of exponents d,d for h=z and min(d,eq), 2d−min(d,eq) for h=z+c. Consequently below eq=d even the abelian p-thickness differs. At and above it, the common graded diagrams coexist with the distinct z=0 quotient.

For the smallest example d=2,e=1,q=2, the graded diagrams are already identical and the unnamed abelian modules both have factors p²,p²,p⁴; setting z=0 reads (p²,p²) versus (p,p³). The missing test is the joint placement of the ideals (z) and (p^j) in the same integral module, not another choice of Jordan basis. These are ordinary algebraic jets; no higher Witt identification follows.
