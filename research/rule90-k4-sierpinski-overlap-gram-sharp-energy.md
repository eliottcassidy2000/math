# The four-vertex XOR overlap has a sharp Rule 90 energy bound

The four vertices are 00,10,01,11, the different occupancies of two named arriving pulses. The six edges of the underlying K4 split into three perfect matchings indexed by their nonzero difference in F₂². A tournament can orient and mark those edges, but there is no translation-invariant tournament orientation: translation by any nonzero difference reverses the endpoints of its matched edges. The canonical data is the three matching types and the distinguished double-occupied vertex. XOR gives the same answer on 00 and 11, while the carry ab distinguishes them. Exactly,
```
a+b = (a XOR b) + 2ab.
```
For several inputs the second binary digit of their sum is the XOR of all pair overlaps, because floor(k/2) mod 2 equals binom(k,2) mod 2. Keeping the integer pair-overlap Gram records more than either Boolean output.

## Exact two-pulse overlap at every displacement

Use the one-sided presentation of Rule 90, D=1+S; the usual centered rule becomes this after shearing and choosing the appropriate parity of the spatial coordinate. At age t the impulse mask is f_t(x)=[x is a binary submask of t]. Stack ages 0,…,2^m−1. The exact pair-overlap count at displacement d is the Laurent coefficient
```
C_m(d) = [z^d] ∏_(j=0)^(m−1) (3+z^(2^j)+z^(−2^j)).
```
At one bit, both absent has two choices of the age bit, both present has one, and the two single occupancies each have one. The former two have displacement zero and are **precisely** the occupancies identified by XOR. The latter two have displacement ±2^j. Multiplying records every ordered pair of marked cells at equal age, with its signed spatial displacement.

In particular C_m(0)=3^m, and splitting the low digit gives
```
C_m(2d)=3 C_(m−1)(d),
C_m(2d+1)=C_(m−1)(d)+C_(m−1)(d+1).
```
For 0≤j<m this gives C_m(2^j)=3^j(3^(m−j)−1)/2. Two unit pulses at separation d retain exactly 2·3^m−2C_m(d) odd cells after XOR; the discarded simultaneous occupancy has size C_m(d). This count concerns equal-age slices, not independently translated windows at different ages.

## The Gram also bounds all signed overlaps at once

For any finitely supported real or integer source weights α_s, mark the integer superposition of the binary masks before reducing by XOR. Put
```
E_m(α) = ∑_(0≤t<2^m) ∑_x |∑_s α_s f_t(x−s)|².
```
Then **E_m(α)≥(3/7)·2^m·Σ_s |α_s|²**. The exponential base 2 is sharp uniformly over source lengths, even with integer weights. This is a structured Gram bound, not a claim about the nonlinear integer difference array.

Indeed, put A(z)=Σ_s α_s z^s and integrate over the unit circle. Parseval gives the multiplier
```
P_m(θ) = ∏_(j=0)^(m−1) [3+2cos(2^j θ)].
```
Write H(c)=5−2c. For c∈[−1,1] the exact identity
```
(3+2c)H(c) − 2 H(2c²−1) = (2c+1)²
```
gives a telescoping lower bound P_m(θ)≥2^m H(cos(2^m θ))/H(cos θ)≥(3/7)2^m. At θ=±2π/3 every factor equals 2. Long integer source words repeating (1,−1,0) concentrate their normalized Fourier energy at those two angles; for fixed m this can also be seen directly by discarding O(2^m) sites at the ends of the repeated word. In the limit their energy ratio is 2^m, proving the sharp base. This is the three-phase signed pattern that makes the worst possible coherent cancellation, despite each individual impulse having mass 3^m.

## Three older mechanisms brought into the same read

- The [Hopf/Sierpiński port recursion](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/hopf_sierpinski_port_recovery_20261023/REPORT.md) retains boundary incidence through a finite transition; here the digit transition retains the simultaneous occupancy count.
- The [four-vertex integral clutch](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/four_vertex_glue_fermat_20261029/README.md) distinguishes binary edges from the integral information behind their pairing. The carry vertex is an explicit small instance of that separation.
- The [Sierpiński covering-clock Fourier modes](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/nim39_fraction_dynamics_20261210/SIERPINSKI-CLOCK-78557.md) use a finite character decomposition. The period-three circle frequencies here give the sharp *exponential energy* obstruction, not a Sierpiński-number covering argument.

The overlap energy retains a specific archive invariant lost under Boolean reduction. To apply this to a marked Gilbreath route or to a local Witt chart, the signed coefficients must be the ones in its actual integral comparison. The binary identity alone does not supply that transfer.

## Literal tournament calibration and full conditioning

[Hadamard's four-vertex Hamilton switch](https://github.com/eliottcassidy2000/math/blob/1f8974d364ec6b613dd4fe65cae2d104edcc4e3b/research/k4-hamilton-xor-and-rule90-sierpinski-overlap.md) gives a literal orientation-based implementation. Two marked input triangles share an edge. The two counts before and after flipping the outer edge are (1,1), (5,3), (3,5), (5,5) for the four occupancies. Their half absolute gap reads XOR; writing H_min for their minimum and G for their absolute gap, the integer overlap is (H_min−1−G)/4. Thus each Gram entry can be recorded by actual tournament reads, not just by naming an undirected K4. [Euler's cyclic-triangle realization](https://github.com/eliottcassidy2000/math/blob/ec5e3c3a71b7db9493d900b99f47801f7c6f3d50/research/rule90-four-vertex-overlap-exact-dyadic-census.md) gives the alternative count 0,1,1,2 on a marked opposite-arc board. Both agree with the Laurent product for dyadic offsets.

The maximum Fourier multiplier is exactly 5^m, attained at zero frequency (long constant source tapes approach it). Thus the exponential condition-number base of this Gram is exactly 5/2; its minimum lies between (3/7)·2^m and 2^m. Knowing this pairwise energy does not recover [Shannon's fourfold marked intersection](https://github.com/eliottcassidy2000/math/blob/8148910860615bc88914e39609b935ce98ca8cd3/research/rule90-tetrahedral-xor-and-fourfold-overlap-carry.md) from a single combined XOR row.
