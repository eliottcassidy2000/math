# The scaled cyclic conductor has displacement length 2t−1

Combine the [scaled wild conductor ring](hadamard-hodge-scaled-wild-trace-guard-conductor-ring.md) with the [scaled cyclic unit displacement ladder](shannon-hodge-wild-cyclic-all-depth-galois-displacement.md). Let O be the cyclic, totally ramified cubic over Q₃ with different exponent 4; write K=ker(Tr/3), δ=ζ₃−1 acting as σ−1 on K, and J=3^eK+3^sZ₃ for 1≤e≤s≤2e. Set t=s−e.

For t≥1, the conductor ring with its Galois action is
```
Z/3^s ⋉ (Z₃[ζ₃]/δ^(2t−1)),
```
after an unmarked choice of generator for K over the cyclotomic DVR. The right summand has square zero, and σ acts on it by multiplication by ζ₃. For t=0 the right summand is zero. In particular there are exactly 3^(s+1) fixed ring elements when t≥1, or 3^s if t=0. The r-th displacement image has order 3^max(0,2t−1−r). The action is trivial for t=1, even though the principal-unit comparison already has a nontrivial displacement at e=1.

Proof. The largest cubic conductor ideal is I=π^(3s−1)O. It contains 3^sO, so after dividing by 3^e and killing the scalar part the difference ideal is
```
K / (K ∩ π^(3t−1)O).
```
Indeed every element of I is in J and its τ-value lies in 3^sZ₃; subtract that scalar without leaving I. Now π^(3t−1)O=3^(t−1)π²O and π²O∩K=δK by the [marked-depth decomposition](euler-hodge-wild-cyclic-marked-depth-graphs.md). Thus the denominator is δ^(2t−1)K. The action, fixed elements and successive image sizes follow from multiplication by δ on the indicated DVR quotient.

Even at the maximal compatible guard s=2e, the conductor-difference image loses one displacement layer relative to the relative principal units: its length is 2e−1 versus 2e. This compares the actions on two explicitly specified finite objects; it does not assert a natural surjection between them or a geometric cycle-lattice result.
