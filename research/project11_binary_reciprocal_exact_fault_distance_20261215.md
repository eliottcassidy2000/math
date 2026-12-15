# Binary distance of two complete normalized reciprocal arms

The [two-arm recurrence result](https://github.com/eliottcassidy2000/math/blob/main/research/project11_two_reciprocal_arms_signed_recurrence_fault_distance_20261215.md) gives distance two in odd characteristic using endpoint sign witnesses. For binary heads the answer is still **two in every degree n≥2 except n=2,3,6,11**. In degrees 2 and 3 it is four. In degrees 6 and 11 it is three. Degree one has only one binary head with nonzero endpoints.

Here the codeword of P is the concatenation of the first n+1 coefficients of 1/P(t) and of 1/P*(t), with P*(t)=t^n P(1/t). The endpoints are both 1. Each arm alone is injective by inversion in F₂[t]/(t^(n+1)), so distance at least two holds always.

## Constructive large-degree obstruction

For any positive k and 4k<n<5k take
    Q = 1+t^k+t^n,      P = Q+t^(2k).
At zero the reciprocal difference is t^(2k)/(PQ). In characteristic two
    PQ = Q²+t^(2k)Q = 1+t^(3k)+t^(n+2k)+t^(2n).
The power t^(2k) from Q² cancels exactly against that from t^(2k)Q. Thus the only left-arm change through degree n is at 2k, since the next possible one is 5k. At infinity the numerator of the reversed reciprocal difference is t^(n−2k). In P*Q* the first possible nonconstant order is n−2k because Q* starts 1+t^(n−k). The next possible change is therefore at 2(n−2k)>n, because n>4k. So each complete arm changes at exactly one named slot. The construction only changes one interior head coefficient.

For n≥21 put k=floor((n−1)/4)≥5. Then 4k<n≤4k+4<5k. The family also covers degrees 9, 13, 14, 17, 18, 19. For the other nonexceptional degrees use dilation t→t^s of the following seed pairs, specified by their base-two coefficient masks (bit i is the t^i coefficient):
    degree 4: 27,21;       degree 5: 57,39;       degree 7: 251,223.
Dilation inserts zeros in both reciprocals and preserves distance, including the full read length n+1. Those seeds and their dilations cover the remaining degrees below 21. For n=6,11 the masks (71,67) and (2065,2049) respectively give distance three.

## Finite exclusions, not an unbounded search

To check whether distance two occurs in any of the four exceptional degrees, enumerate P with both endpoints 1 and flip a single nonconstant coefficient in its left reciprocal. There is a unique candidate Q: invert the altered jet modulo t^(n+1), and require its degree and endpoints to match. Test that its right reciprocal also differs in exactly one place. This is exhaustive because each complete arm must differ somewhere. The [exact replay](https://github.com/eliottcassidy2000/math/blob/5463fa516086590b42298a71f135693a0e0474e9/research/project11_binary_reciprocal_exact_fault_distance_replay_20261215.js) finds no such pair in 11,472 tests over these four degrees; all seven head pairs in degrees two and three give the minimum four. The replay also checks the explicit constructive families through degree 200, but the interval proof is uniform.

Thus two complete normalized arms still generally cannot correct one wrong symbol over F₂; they can at n=2,3,6,11. Faults are counted in the normalized reciprocal streams, not after an arbitrary nonconstant base anchor nor after nonlinear inversion to head coordinates. The [bounded Project 11 arm interface](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5fc7aa58aba70452966034e3da0850f9be41d2a8/sources/project11-certified-ferrers-pivot-two-armed-read-20261215.md) can accommodate model multipliers when the relevant spare degree is supplied; neither this distance theorem nor the examples claim that the released source uses characteristic two or selects these heads.
