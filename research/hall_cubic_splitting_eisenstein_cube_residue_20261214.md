# A single Eisenstein cube-residue test for Hall cubic splitting

The [3-isogeny test](https://github.com/eliottcassidy2000/math/blob/e49b5113c6a49d9400af2705a858a138fff489b8/research/hall_cubic_ordered_roots_three_isogeny_20261214.md) has a multiplicative form that works in **both** prime lanes, and marks the two oriented irreducible offsets. For p>3 take k≠0 with d=−27k⁴+9k²−1≠0. If d is nonsquare, the type is (1,2). Otherwise take s²=d and set (X,Y)=(3−27k²,−27ks). Choose c²=−3 in L=F_p(c), which is F_p or F_{p²}. Choose the sign of c so that B=Y+3c is nonzero. Then
```
split        iff B^((|L|−1)/3) = 1;
irreducible  otherwise.
```
The nontrivial cube roots of unity mark the two oriented 3-cycles. Away from the zero-factor locus, negating s or changing the sign of c inverts the cubic character. This gives an odd-modulus multiplication-table dictionary: first read the square class of d, then read a cube class in the multiplicative group of the base field or its quadratic extension. It does not try to infer a cube class from the quadratic sign.

## Identity and descent

If (X,Y)=Phi(z,y) for Phi(z,y)=((z³+4)/z²,y(z³−8)/z³), then
```
Y+3c = ((y+c)/z)³.
```
Indeed (y+c)³=y(z³−8)+3cz³ since c²=−3 and y²=z³+1. The preimages of a finite point have z≠0. Conversely take W³=Y+3c in L and put V=X/W. Then V³=Y−3c, because X³=(Y+3c)(Y−3c). In particular W≠V. Recover
```
z=2c/(W−V),    y=c(W+V)/(W−V).
```
The relation W³−V³=6c gives y²−1=z³; the formulas (y+c)/z=W and (y−c)/z=V give Phi(z,y)=(X,Y). If c is rational this is already an F_p lift. Otherwise W^p W is in F_p, and its cube is X³. Cubing is injective in F_p when c is nonrational, so W^p=V and V^p=W. As c^p=−c, both recovered coordinates are rational. This proves the criterion in the inert lane as well.

Over L, multiplying W by a cube root of unity and V by its inverse cycles the three points in the lift. For the split lane Frobenius multiplies W by the displayed cubic character. In the inert lane this is the action of Frobenius squared: the actual Frobenius permutation is still even on the oriented fiber, so the square action reverses its two possible nontrivial labels. The [ordered-root model](https://github.com/eliottcassidy2000/math/blob/e49b5113c6a49d9400af2705a858a138fff489b8/research/hall_cubic_ordered_roots_three_isogeny_20261214.md) identifies the lift with cyclically ordered root triples. This marks offsets after choosing orientation, not an absolute identification of the two 3-cycles. When X=0 one factor vanishes. For membership use the other factor as prescribed. To retain a fixed orientation convention with c held fixed, use the inverse character of Y−3c at Y+3c=0: the identity (Y+3c)/X³=1/(Y−3c) removes the cubic zero.

[Replay](./hall_cubic_splitting_eisenstein_cube_residue_replay_20261214.js): 4,324 oriented points across primes 5 through 211 agree with direct root counting and with the isogeny image criterion. This is a finite arithmetic test for one Hall gauge family, not a result on fixed-order Erdős #600.
