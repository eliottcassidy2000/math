# Exact Frobenius census for Berggren’s quartic in characteristic three

The [wild Artin–Schreier and Kummer closure](https://github.com/eliottcassidy2000/math/blob/c9e77ae8157a377d468106b405b645c108f9e9dd/research/berggren-characteristic-three-artin-schreier-closure-zeta.md) gives the genus-five numerator. Together with the three marked pairings, it determines the count of **each** of the five unbranched quartic splitting types over every F_(3^n), not merely the completely split type.

Put q=3^n. Define traces u_n,v_n by (u_0,u_1)=(2,−2), (v_0,v_1)=(2,0), with u_(n+2)=−2u_(n+1)−3u_n and v_(n+2)=−3v_n. These are the elliptic traces from the numerator. Count values λ∈F_q^×, excluding both branch values 0 and infinity. Let x,y,z,j,k count the respective cycle types (1,1,1,1), (2,2), (3,1), (2,1,1), (4). Then
```
E = (q−1)/2;
x = (q−7−2u_n−3v_n)/24;
y = (E−u_n)/3−x;
z = (2E+u_n)/3;
j = (q−3−4x−z)/2;
k = E−j.
```
For q=3 the list is (0,1,0,0,1). For q=9 it is **(1,1,2,0,4)**. Thus there are no unbranched fibers with exactly two rational ports over either of those fields, though that type is not geometrically forbidden.

## Five named reports determine the five types

The discriminant sign gives E even permutations and E odd permutations, as Frobenius is even precisely when −λ is square. The full S₄ closure has q+1−2u_n−3v_n rational points. Its eight points over 0 and infinity are all F₃-rational: each Artin–Schreier branch point on the intermediate has both normalized Kummer units square (residue one). This also follows from the two-pole split in the explicit model. Each completely split unbranched fiber contributes 24 rational points and no other unbranched fiber contributes any to the closure. This gives x.

For the third report, quotient by the subgroup fixing a pairing of the four ports. The resulting cubic resolvent is the quotient of the oriented Artin–Schreier curve by (u,v)↦(−u,−v), since z_0=1+uv and λ=−u² are fixed. In the hyperelliptic coordinates w=u+u⁻¹ the involution is (w,v)↦(−w,−v); this is the elliptic quotient W²=X(X³+X²+X+1), of trace u_n. Above each branch value there is one rational point, because the S₃ inertia acts transitively on the three pairings. Its unbranched point count is q−1−u_n. On the three pairings, identity and double transposition each fix three; a three-cycle fixes zero; both odd types fix one. Thus 3(x+y)+E=q−1−u_n.

Finally the original four-sheet source is a projective line with four rational branch points in total. Thus 4x+z+2j=q−3. Putting these named observations together gives the stated census. The exact disjointness/equality of the three pairings is essential: using just the parity and only the original quartic point count would not separate all five types.

This is the characteristic-three counterpart of the [genus-zero census at five](https://github.com/eliottcassidy2000/math/blob/46578c96035afe2d95f2f05865504166f2f0fb97/research/berggren-tetrahedral-closure-frobenius-exact-fiber-census.md), not a claim about the distribution of arithmetic prime inputs along the integer Berggren tree.
