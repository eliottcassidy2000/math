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

## Sharp counts at prescribed hole density

[Parmenides independently derives the Gaussian and a bulk divisor-covariance law](https://github.com/eliottcassidy2000/abstract-structures/blob/1a7146879d2a788de3c693723ddd426c0425ad7e/abstract-concepts/gilbreath-three-port-hole-density-and-divisor-covariance.md). Here the weighted arm formula gives the finer **individual-size** asymptotic far beyond the Gaussian window. Let a(t,k) count qualifying menus with exactly k holes. Uniformly for α=k/t in any compact subinterval of (0,1/2), put
```
 z=α(1−α)/(1−2α)²,  λ(z)=(1+sqrt(1+4z))/2,  ν(z)=z/(1+4z)^(3/2).
 a(t,k) ~ K(z) λ(z)^t z^(−k) / sqrt(2πtν(z)).
```
In particular the exact-size probability under uniform qualifying menus has exponential rate log φ − log λ(z) + α log z, with its prefactor also determined. This covers densities such as one hole per three sites, not just small shifts around 27.64%.

**Local estimate.** First extract the coefficient in the *marked* polynomial by Cauchy integration on the radius-z circle. The real-z total excess weight between marked and unmarked is O(λ(z)^t exp(−c sqrt(t))) by the multiple-mark estimate, and their coefficient difference is nonnegative and at most that bound times z^(−k). It is negligible relative to the asserted prefactor.

For the marked integral, discard r>sqrt(t) in absolute value on the entire circle by positivity and the real-z arm bound. In a fixed sufficiently small angular neighborhood of zero, both roots continue analytically from their real values. Their modulus ratio stays below one, the geometric sums for K stay absolutely convergent, and the same product expansion for r≤sqrt(t) gives K(w)λ(w)^t plus O(λ(z)^t exp(−c sqrt(t))), with w=z exp(iβ). Here the remainder from extending the r-sum is bounded using |λ(w)|≤λ(z) and |θ(w)|<1 on that neighborhood. The first two angular Taylor terms of log(λ(z exp(iβ))/λ(z)) are iαβ−ν(z)β²/2. The phase iαtβ cancels the Fourier factor, so the central integral is Gaussian.

On angles a fixed distance from zero, both roots of x²=x+z exp(iβ) have modulus at most (1−δ)λ(z), uniformly on the chosen compact tilt range. Indeed the triangle inequality gives |x|≤λ(z); equality would require x and z exp(iβ) to align and x² to share the same direction, forcing x positive and β=0. For roots of modulus at most q, P_ℓ(w) has modulus at most (ℓ+2)q^(ℓ+1), by expanding the divided difference of powers (also valid at equal roots). Across at most sqrt(t) paths, the extra factors contribute exp(O(sqrt(t) log t)), while the total path length is t−O(sqrt(t)), giving exponential decay. Between the central scale t^(−1/2) and the fixed angular neighborhood's edge the real part of the Taylor estimate bounds the integral by a Gaussian tail. Putting these estimates together proves the stated uniform asymptotic without assuming the actual prime-gap tape is random.
