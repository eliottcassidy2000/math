# Two Hasse marks force at least 85 digits at the critical moment

At moment 2489 the digit cap is D=4978. Any modular-only collision with two vanished Hasse marks has nonzero terminal carry b divisible by 289, by the [marked threshold theorem](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md). Here is a length lower bound that uses **both** marks. It is a continuous relaxation, not a shortest witness.

Order the digit differences from highest to lowest real weight, so |b|=|Σ d_i a^i|/81 for a=64/81. Reversal preserves both zero moments, and zero padding at the low-weight end preserves the normalized weighted sum. To exclude all L≤84, consider indices 0,...,83 and relax to real |d_i|≤D with Σ d_i=Σ i d_i=0.

Subtract from a^i its line through the two real points at indices 20.5 and 62.5. Strict convexity leaves a positive residual on the outer 21 indices at each end and a negative residual on the middle 42. Taking d_i=+D on the two ends and −D in the middle attains the box bound, since that symmetric sign pattern already has both moments zero. Thus the exact continuous maximum is

    (D/17)(1−a^21)^2(1−a^42) = 288.662429… < 289.

The strict comparison is the integer inequality
```python
assert 4978*(81**21-64**21)**2*(81**42-64**42) < 17*289*81**84
```
It contradicts the boundary divisibility and proves L≥85. Merely relaxing integrality at length 85 does not by itself decide feasibility there. This complements the [two carry envelopes for one mark](https://github.com/eliottcassidy2000/math/blob/6e248fb25d4ca64690644a9bff11a8497c0a529a/research/principia-one-hasse-mark-shortest-resonance.md): rather than assuming the two-moment image has no gaps, bound its one relevant supporting direction.

Three archive transfers: the [Ferrers sphere cancellation directions](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ferrers_tetrahedron_riemann_sphere_triplets_20261208/README.md) suggest subtracting the two directions annihilated by the marks; the [Dehn corner packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/dehn_corner_packing_leech_zero_sections_20261201/README.md) supplies the distinction between a sharp continuous relaxation and a lattice lift; the [prime hexagon integral duality square](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/prime_hexagon_duality_square_twin_wheel_20261208.md) motivates retaining the full 289-divisibility condition after taking that relaxation. This is a bound in the unrestricted signed carry model, not the pinned phase.
