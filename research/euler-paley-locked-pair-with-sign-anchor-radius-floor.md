# A nonopposite locked pair plus a sign pair forces a positive radius floor

The [small-radius law for opposite pairs and independent singletons](https://github.com/eliottcassidy2000/math/blob/ad1b2e7c0be5bedf66daa8c5558b772e0290ffb8/research/shannon-paley-mixed-pair-single-minimax-radius-tails.md) has no positive floor. A different relative unit in a [locked block](https://github.com/eliottcassidy2000/math/blob/e6f1f1547da257f5a61eecc7503b7fd90d4dbd95/research/euler-paley-frobenius-phase-locked-blocks.md) can create one. On a fixed extension class, take one block ±cos U and a second block cos(V−a), cos(V+a), where 0≤a≤π/2 and 2a is the smaller angular separation. The two ordinary Frobenius fields are distinct, so their limiting angles are independent uniforms.

The infimum of the normalized half-range of these four choices is

    (1/2) min(cos a, sin(2a)).

Indeed the opposite pair always straddles zero; taking U=π/2 collapses it to zero and is optimal for any fixed V. By symmetry it suffices to vary V from 0 to π/2. Up to π/2−a the two cosines are nonnegative, giving range cos(V−a), whose minimum on that interval is the smaller endpoint value cos a or sin(2a). Thereafter the signs differ and the range is 2 sin V sin a, increasing and already equal to sin(2a) at the boundary. This proves the formula, including both endpoints.

For phase separations 60°, 90° and 120° the floors are sqrt(3)/4, sqrt(2)/4 and 1/4 respectively. Below the floor the limiting small-radius probability is zero, not a higher power of the radius. The lower endpoint is genuinely approached on the fixed extension class by the independent-field equidistribution; any fixed number of independent singleton choices does not change it, since they can all be placed approximately at zero. This theorem is conditional on the specified phase-block structure, not on a realization of these four options as one face-alias list and not a BSD implication.
