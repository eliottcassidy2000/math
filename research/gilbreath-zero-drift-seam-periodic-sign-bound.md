# The zero-drift seam improves the uniform mixed-periodic Gilbreath bound

In the [mixed q-periodic flat nonzero residue model](https://github.com/eliottcassidy2000/math/blob/38822fed9d8858ff752229e6019fd49965111af2/research/gilbreath_periodic_sign_flat_residue_discriminant_test.md), the current all-template loss improves to
```
t <= q² − (0.6353333567…+o(1)) q^(3/2)
loss coefficient = 1/sqrt(393/(8π²) − 5/2).
```
Here t counts input primes/residues; strict signs extend to a mixed period of length q, where q is odd prime. The new ingredient is a constraint coupling the two sides of the zero-drift phase. It does not contradict [the sharp one-sided relaxation](https://github.com/eliottcassidy2000/math/blob/3a9e2fbb9bc0345ad8b28a6bc397bf6c65243035/research/ramanujan_gilbreath_sharp_integer_ray_relaxation_and_alternating_local_saturation.md).

## Lift across the exceptional phase

Use n=q−1−floor(t/q), C the nonzero period sign sum, and D the least positive magnitude representing ±(2C)^−1. Let W=n+1. We prove D≤3W/2 when q>30W, which suffices asymptotically. The [previous phase argument](https://github.com/eliottcassidy2000/math/blob/e73003ab97d4187a8f9337a41301ff0cd67c7d74/research/nemenyi_gilbreath_periodic_uniform_gcd_contraction.md) gives D≤2n under this hypothesis.

Write the j-th phase residue as B_j+A_j k after k periods, with A_j=C(j−j_*), where j_* is the unique zero-drift phase. Use coordinates z=j−j_*. For z≠0 the representative of the zero block k_z lies in the surviving suffix of width n. Near z=0, if the local phase indices wrap past the original end of the period, transport k_z by one block. This follows from B_(j+q)=B_j+A_j, A_(j+q)=A_j. All four ordinary phases z=−2,−1,1,2 thus have representatives in a common interval of width at most W.

Write x_z=B_(j_*+z)/C, so x_z=−z k_z for z≠0 and x_0=X, not assumed zero. Consecutive second differences of x are ±2D in F_q. Set a_−=k_−1−k_−2 and a_+=k_2−k_1. The equations at z=−2 and 0 are
```
X − 2a_− = ±2D,       X − 2a_+ = ±2D.
```
If D>3W/2 their signs must agree: otherwise a_−−a_+=±2D modulo q, incompatible with width 2W. Hence a_−=a_+=a. The equation at z=−1 then gives
```
k_−1 − k_1 = 4a + 2D m,      m in {−3,−1,1,3}.
```
All congruences of bounded differences here lift to equalities by q>30W and D≤2n. Negating the k tuple and signs if necessary, put a=−u with 0≤u≤W. The two equal downward steps imply k_−1−k_1≤W−2u, while this difference is ≥−W. The displayed middle equation excludes m<0 since 2D>3W; m=3 is also impossible since 6D−4u>W. Thus m=1 and
```
2D−4u <= W−2u   ⇒   D <= W/2+u <= 3W/2,
```
contradiction. The four ordinary phases around the seam suffice. Direct replay rejected all 2,795,040 candidates (W,D,u,m) with W≤160 and 3W/2<D≤2W.

## Recount the contracted rays

For D≤n keep the [existing smaller coefficient](https://github.com/eliottcassidy2000/math/blob/8397b0362dcb6e6ff45e840930fb78ad589f9a4d/research/nemenyi_gilbreath_periodic_turn_contractions_straight_stride_frontier.md), namely 3/2+9/π². For D>n all legal phase triples are turns. Apply the [gcd predecessor count](https://github.com/eliottcassidy2000/math/blob/e73003ab97d4187a8f9337a41301ff0cd67c7d74/research/nemenyi_gilbreath_periodic_uniform_gcd_contraction.md) in the translated hexagon of width W, using D/W≤3/2. At gcd k≥3 set δ=1/(k−1) and rescale centered coordinates by W. A sufficient condition for the contraction (k−1)/k to remain inside is a,b≥−1+δ/2 and a+b≥−1+2δ. Its area is 3−3δ−δ²/4: for s=a+b the slice length is s+2−δ on [−1+2δ,δ/2], and 2−s on [δ/2,1]. Summing primitive densities as in the cited argument discards
```
sum_(k>=3) (3−3/(k−1)−1/(4(k−1)^2))/(ζ(2) k²)
= 11/2 − 131/(16ζ(2))
```
in area units. Thus q≤(131/(16ζ(2))−5/2)W²+O(W log²(2+W)). This coefficient also dominates the small-stride coefficient. For q≤30W the same estimate holds with the error term enlarged. Replacing W by n+1 costs only lower order and yields the stated saving.

The gluing step is the extra datum: the exceptional phase does not contribute a witnessed zero-block index, yet its one residue X must match both sides. A one-sided local walk throws away exactly this compatibility. No claim is made for uncontrolled sign words or the full prime array.
