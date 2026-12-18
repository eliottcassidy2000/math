# The named reserve's unglued port inventories have a quartic quasipolynomial

The [137-progression census](https://github.com/eliottcassidy2000/math/blob/070917b630229a50733a7245db908740e7896b06/research/shannon-named-steiner-137-inventory-closure-census.md) uses the five singleton-port charges W=(1,−2,4,−8,16). For any mixed type, the number A(k) of k-element multisets with total port charge zero mod 11 is exactly

    A(k) = [binom(k+4,4)+5 c_(k mod 11)]/11,
    c = (2,−1,−3,4,−3,−1,2,0,0,0,0).

All weights are 1 mod 3. Thus a mod-33 port charge, once it is known to be divisible by 11, is determined by k mod 3; there is no second independent congruence within an individual type. The [three-type transfer](https://github.com/eliottcassidy2000/math/blob/1d60da74f201d8ea2aa57b2a57a6d4983b7a0a5d/research/tournament-31-port-charge-three-phase-140-inventory.md) still checks compatibility of those mod-33 residues across the clocks. When those total residues match, the raw scalar inventory is A(k_X)A(k_Y)A(k_Z); signed displacement and physical placement are subsequent constraints.

## Roots-of-unity filter

Modulo 11 the five weights are the subgroup of nonzero squares. Let ζ be a primitive 11th root. For any nonzero Fourier mode l, the generating function of the weighted multisets is the reciprocal of the product of 1−ζ^(lw)t over those weights. Multiply numerator and denominator by the complementary five-factor product. The denominator becomes (1−t^11)/(1−t); the two numerators (after multiplication by 1−t) are conjugate under any nonsquare multiplier and have degree at most six. Five Fourier modes contribute each numerator; the zero mode contributes (1−t)^(-5). Thus

    Σ A(k)t^k = [ (1−t)^(-5) + 5 C(t)/(1−t^11) ] / 11,

with deg C≤6. Compute its seven coefficients by counting the first seven k directly, or expand the two complementary products. The identity also gives exact periodicity of the correction term at all lengths.

For the six candidate profiles at 137 still standing after the two physical exclusions, the raw scalar counts (before signed or physical constraints) are

    (0,10,8): 4095       (3,7,8): 6750       (3,10,5): 5005
    (4,5,9): 3575       (4,8,6): 4500       (5,6,7): 6600.

The [signed pair-closure census](https://github.com/eliottcassidy2000/math/blob/070917b630229a50733a7245db908740e7896b06/research/shannon-named-steiner-137-inventory-closure-census.md) cuts the first three to 1120,6450,4095 respectively and does not cut the last three. This distinguishes which loss truly comes from retaining the individual port lengths. These are inventory counts; no 137-progression placement is claimed.
