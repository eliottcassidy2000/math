# Weighted count and Gaussian hole density of the three-middle menus

The [three-middle criterion](https://github.com/eliottcassidy2000/math/blob/273891ccbbf492fded61f356ff63dcfc3b119b73/research/weil-gilbreath-one-sided-hole-exact-three-port-difference-test.md) for nonempty H⊆[1,t], when 3t≤D, is that there is a missing positive distance u≤min H. [Neményi's count](https://github.com/eliottcassidy2000/math/blob/f655006ac4584bcb151adeb030b545e0eb27cd63/research/nemenyi-gilbreath-three-middle-hole-menu-asymptotics.md) treats each qualifying menu equally. Weight a qualifying menu by z^|H| and let Z_t(z) be the sum. For every compact subset of the real interval z>0, uniformly on that subset,
```
λ=(1+sqrt(1+4z))/2,   θ=λ/sqrt(1+4z),
Z_t(z)=K(z) λ^t (1+O(exp(−c sqrt(t)))),
K(z)= [z/(λ−1)] [θ/(1−θ)].
```
The unweighted value K(1)=φ³ matches the previous count. Under uniform sampling among qualifying menus, the number of holes satisfies
```
(|H| − [(1−1/sqrt(5))/2] t)/sqrt(t) → Normal(0, 1/(5 sqrt(5))).
```
Thus the hole density tends to about 27.64%, even though most of these menus have at least one adjacent pair. This is a model of formal raw menus, not of actual prime gaps.

## Weighted arm argument

Write μ=1−λ and Δ=λ−μ. The independent-set polynomial of a length-ℓ path is (P_ℓ(z)=(λ^{ℓ+2}−μ^{ℓ+2})/Δ), from the recurrence with initial values 1 and 1+z. At fixed r=min H and missing u≤r, the distance-u chains past r are u disjoint paths. Delete the vertex r+u if present, and multiply their polynomials by z for the forced hole at r. For fixed r,u the weighted arm divided by λ^t tends to z λ^(−r−1) (λ²/Δ)^u.

For uniformity, P_ℓ(z)≤D_z λ^ℓ with D_z=(1+z)/λ≥1 by the first two cases and the recurrence. The tail with r>sqrt(t) after division by λ^t is bounded by z times the tail of Σ_r r(D_z/λ)^r; D_z/λ<1 uniformly on each compact positive z-range. For r≤sqrt(t) every path has length at least sqrt(t)−3, and the product of Binet relative errors is O(exp(−c sqrt(t))) uniformly, since |μ|/λ has a uniform upper bound less than one. The limiting marked sum therefore has coefficient Σ_(r≥u≥1) z λ^(−r−1)(λ²/Δ)^u, which evaluates to K(z).

Multiple marks remain negligible with weights. For u≠v≤r≤sqrt(t), place disjoint constant-size gadgets, each consisting of a prospective distance-v pair and its distance-u neighbors, wholly beyond r. There are a positive constant times t such gadgets because each translates a set of at most six sites and overlaps at most 36 other translates. On any one gadget, condition on an admissible outside assignment under the no-distance-u law. Making the two specified sites holes and the other gadget sites nonholes extends every such assignment. Its conditional weight fraction has a uniform positive lower bound on compact positive z-ranges: at most 2^6 local completions, each weight lies between min(1,z)^6 and max(1,z)^6. This estimate survives conditioning on previous gadgets failing because they lie entirely outside the current gadget. Avoiding distance v then costs an exponential factor. The tail in r was already estimated, giving the same stretched-exponential error when removing the extra marks.

## Fluctuations and their separation from the midpoint clock

Put z=e^s. Differentiating log λ(e^s) gives the tilted mean density ((1−(1+4z)^{-1/2})/2) and the tilted variance coefficient (z(1+4z)^{-3/2}). Substitute z=e^(s/sqrt(t)) into the **uniform positive real** weighted asymptotic, divide by Z_t(1), and subtract the linear term in the moment generating function. Taylor expansion gives the centered Gaussian limit above, with no differentiation of an asymptotic error term. Expanding instead under a fixed tilt z₀>0 gives the same Gaussian statement about that tilt with its stated mean and variance coefficients.

For each fixed missing distance u and first hole r, the weighted arm estimate gives the same limiting Gaussian for the hole count conditional on (u,r). Multiple admissible differences have vanishing weight and the r-tail is uniformly small, so asymptotically the Gaussian fluctuation is independent of the discrete missing-distance/first-hole marks. The exact mark law at z=1 is the one in the previous count; the new point is that it does not shift the hole-count fluctuation on the sqrt(t) scale.

**Finite check.** Enumerating every 16-bit mask gives weighted totals 276.296875, 5,566, and 208,348 at z=1/2,1,2. The corresponding marked totals from the path recurrence are 700.83203125, 9,277, and 267,856 and agree with literal enumeration of all valid (H,u) pairs. This checks the weighted arm mechanism; the limiting law follows from the estimates, not the short census.
