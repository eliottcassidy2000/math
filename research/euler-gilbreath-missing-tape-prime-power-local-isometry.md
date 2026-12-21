# The missing crown swap is a local isometry at every prime-power precision

The [prime-local comparison](https://github.com/eliottcassidy2000/math/blob/3f9a3d8a1c654bf521ebbeb0a1341242d6aa4189/research/gilbreath-missing-crown-pair-local-conjugacy-height-barrier.md) for retained-offset sets A and B differing by 10↔18 lifts to an isometry of Z_p for every p>11. It preserves the entire multiset of retained valuations, not merely the number of unit residues. For p≠17 it preserves the individual valuation at each common retained site. At 17 it can preserve the multiset but cannot keep all common sites named while also transporting the swapped site as a valuation register.

For p≠17, put u=−10, v=−18. Swap the two balls u+pZ_p and v+pZ_p by translations x↦x+v−u and x↦x+u−v, fixing the complement. No common retained root lies in those balls, by the difference factorization in the linked note. In either ball, the translation is an isometry; across different residue balls all pair distances have valuation zero. Thus the resulting involutive isometry sends the old retained roots to the new retained roots, fixing every common one. Equivalently the valuation v_p(x+10) is carried to v_p(x'+18) and each common valuation is unchanged.

At 17, the u-ball has common retained center −78, and the v-ball has common retained center −52. The distances within those balls are 68 and 34, both of valuation one. Swap the balls instead by the affine map
```
x ↦ −18 + (x+10)/2
```
from the u-ball to the v-ball, with its inverse on the v-ball. It sends −10 to −18 and −78 to −52, hence preserves the retained valuation multiset by exchanging the two named common centers. Keeping *both* common centers fixed under an isometry sending −10 to −18 would be impossible: the distance from −10 to −78 has valuation one, but the distance from −18 to −78 has valuation zero. More generally any exact transport of each named valuation would have to send the corresponding centers accordingly, by evaluating at the center (valuation infinity).

Reduction of these isometries modulo p^j gives compatible bijections at every j. In particular, all joint counts for functions symmetric in the retained valuations agree at every finite precision, including counts stratified by any valuation profile. The balls are just an exact two-chart construction; no (p)-adic approximation is needed.

The lifted address of the actual reference root still has no integral conjugate. At 17 the reference root lies outside both moved balls because all its old retained terms are prime larger than 17, so the higher-precision map fixes it there. At 23 and 29 the map translates it by +8, whereas infinitely many other primes fix it, forcing any single integer lift to equal the original root. This is a local-to-global obstruction for this marked comparison only; it does not rule out unrelated prime occurrences of the other tape.
