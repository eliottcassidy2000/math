# Eight Pham corners give integral duals for the eight-plane lattice

The [3-primary test](https://github.com/eliottcassidy2000/math/blob/aa58f3ccaf79d8f41366015f9ed0e46ebf2dcd40/research/hodge-eight-plane-three-primary-overlattice-census.md) used three alternate planes and an ordinary real sphere. Replacing the opposite rays in the sphere by selected sixth-root rays yields **individual integral duals**. In particular the nine known classes on the pinned sextic are saturated **also at 2**, hence at every prime. This does not produce a new algebraic cycle in their orthogonal complement.

## A ray corner that pairs to just one marked plane

On the complex Fermat sextic, use coordinates x₀,…,x₅ grouped as (01),(23),(45), with marked planes L_s cut by x_(2j+1)=i s_(j+1)x_(2j), j=0,1,2. In the affine chart x₅=i the equation is Σ_(a=0)^4 x_a⁶=1. For each a allow two rays:
```
a=0,2,4: angles 0°, 60°;
a=1,3:   angles 0°,120°.
```
Over every choice of five rays take the closed simplex x_a=exp(iθ_a) t_a^(1/6), with t_a≥0, Σt_a=1. Orient by the fixed simplex variable order and multiply by (−1) to the number of second-ray choices. The signed sum of all 32 simplices is an integral 4-cycle Γ: on every face t_a=0 the two choices in that coordinate become identical maps and have opposite signs.

The ratios ±i are not ratios of any two sixth-root phases. So when Γ meets L_s, x₀=x₁=x₂=x₃=0. The last pair requires x₄=s₃; the allowed rays admit +1 only. For s₃=+1 the only candidate is the pole x₄=1. The four first coordinates are a local complex chart there, with x₄ the holomorphic branch near 1 of (1−Σ_(a<4)x_a⁶)^(1/6). On the corner this branch is positive. Locally the oriented cycle is, up to a common sign, the product of four paths, each running into 0 along its second ray and out along its first. This follows from the simplex orientation in t₀,…,t₃; the coordinate radial changes t_a=|x_a|⁶ preserve orientation.

In each of the first two complex coordinate pairs (u,v), intersect this product corner with v=i s u. Equivalently take the planar intersection number of the path in v with i s times the path in u. To compute that number, cut both paths at the boundary of a small disk and replace them relative endpoints by generic arcs. The relevant local degree is unchanged (the two boundary ray sets are disjoint); its magnitude is 1 exactly when their four endpoints alternate on the boundary, and is 0 otherwise. For s=+1 the rotated u rays have angles 90°,150° while the v rays have angles 0°,120°; these alternate. For s=−1 the rotated u rays have angles 270°,330° and they do not alternate. The two independent complex pair equations give the product of these local degrees. Therefore
```
Γ·L_(+,+,+)=±1,   Γ·L_s=0 for every other s.
```
Orient Γ so the first value is one. Also Γ·h²=0 because the hyperplane bundle is trivial on the affine chart containing Γ.

Changing signs in the odd coordinates gives the analogous dual Γ_s for each marked plane; the Fermat equation is invariant under these sign changes, and the hyperplane class is unchanged. Take any standard plane P, with h²·P=1. The test class [P]−Σ_s(P·L_s)Γ_s now pairs to one with h² and zero with every L_s. Thus the complete matrix of pairings of the nine marked generators against nine integral test classes is the identity. This proves integral saturation, and even exhibits a split inclusion as abelian groups. It is not an orthogonal integral splitting.

Finally transport along the smooth locus in the complex projective linear system containing the eight fixed planes. It is connected and contains the Fermat and pinned fibers; the fixed planes and h² give constant classes under transport, and the nine dual tests transport as integral topological classes. This proves the same saturation on the pinned sextic. Combined with the [known Gram Smith form](https://github.com/eliottcassidy2000/abstract-structures/blob/6e78f1d8781fbc1c6596fe021090996e486a9460/abstract-concepts/eight-plane-face-coherence-blind-characters-and-cycle-projector.md), all its finite discriminant factors are now pairing defects, not unsaturated generators of this rational span. Finding a complementary Gysin image or lifting the marked residue remains a different problem.
