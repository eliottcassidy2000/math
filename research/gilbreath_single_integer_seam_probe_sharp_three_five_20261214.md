# One integer Gilbreath seam probe, with sharp scales three and five

2026-12-14. [Euler's three-offset seam](https://github.com/eliottcassidy2000/abstract-structures/blob/e981c4a71c6ab6909d411629ee9eebc44f1beac1/cards/marked-ray-escape/gilbreath-three-offset-exact-residue-seam.md) reads a midpoint and up to two further formal perturbations. These can be packed into **one integer apex**: scale five for arbitrary nonzero fine slots, and scale three when the slots are complementary. The sharpness concerns single fixed cell stamps and an apex-only decoder, not general algorithms that read the driver tape.

## Form of the decoder

In a cone (L, m u_1, ..., m u_k, R), let L=mq_L+s_L and R=mq_R+s_R with 1<=s_L,s_R<m. Use q_L+1/2 and q_R+1/2 as the reduced midpoints, and u_i as the reduced interior. By the [half-integer quotient](gilbreath_mod_three_cliff_seam_half_integer_quotient_20261214.md), before first meeting either route is affine on its entire starting unit cell, with slopes sigma_L and sigma_R in {−1,+1}. Extend to closed cell endpoints by continuity; we occasionally stamp endpoints in the lower bound. With d the signed difference of the final two midpoints, a formal perturbation (x,y) reads |d+sigma_L x−sigma_R y|. Here d is an integer; the true output is obtained at x=s_L/m−1/2, y=s_R/m−1/2, then multiplying by m.

### Arbitrary slots: stamp (3,4) at scale five

Use the integer cone

    (5q_L+3, 5u_1, ..., 5u_k, 5q_R+4)

with apex Y. This encodes normalized offsets 1/10 and 3/10; equivalently,

    Y = |5d + sigma_L/2 - 3 sigma_R/2|.

Set v to the nearest integer to Y/5. Since the perturbation is at most two in the displayed equation, v=|d| unambiguously.

- If v>0, let j=Y−5v. Then j∈{−2,−1,1,2}; write alpha=sign(d)sigma_L, beta=sign(d)sigma_R. Its unique decomposition j=(alpha−3beta)/2 gives beta=−sign(j) and alpha=2j+3beta. The true height is mv+alpha(s_L−m/2)−beta(s_R−m/2). It is nonnegative since each actual initial offset has magnitude strictly less than half a cell.
- If v=0, then Y=1 for equal slopes and Y=2 for opposite slopes. The true height is respectively |s_L−s_R| or |s_L+s_R−m|. None of the individual signs is required in this case.

### Complementary slots: stamp (2,1) at scale three

When s_R=m−s_L use instead the cone

    (3q_L+2, 3u_1, ..., 3u_k, 3q_R+1).

Now Y=|3d+(sigma_L+sigma_R)/2|. Again v=nearest integer to Y/3=|d|. For v>0 let j=Y−3v; then the true height is mv+(2s_L−m)j. For v=0 it is |2s_L−m|Y. Hence one fixed canonical chart reads both possible orientations of a maximal mod-6 prime run: when s_L=2 its stamp is the actual row; when s_L=1, it reads the reflected-slot lift via the signed remainder, without rerunning the prime cone.

## Optimality in the fixed-stamp model

The admissible scale S is a positive integer. A chart picks integer stamps b_L,b_R in [0,S], independent of the quotient indices and the interior, replaces the exterior heights by Sq_L+b_L, Sq_R+b_R, and scales the interior by S. The decoder sees the unsigned apex and the desired fine slots (not the driver history or the quotient apex from a second run). Set A=b_L−S/2, B=b_R−S/2. Its reading for d>0 is Sd+sigma_L A−sigma_R B; take d large enough that it is positive.

All signs and all positive integer d are possible even with **one** middle driver: choose a large integer driver a and start reduced midpoints at a+sigma_L(d+3/2) and a+sigma_R(3/2). After the first two folds the difference of the midpoints is d. Thus the collisions below are on genuine one-middle cones, not just formal jet states.

For arbitrary slots it suffices to fix m=5, s_L=1, s_R=2, so the actual lifted correction is −3 sigma_L/2 + sigma_R/2 and distinguishes all four sign pairs when d is fixed.
- A zero stamp offset loses the corresponding sign. Equal magnitudes |A|=|B| cause two sign pairs to collide at zero perturbation. Either case fails at a fixed d.
- For S=1,2 those exhaust the choices. For S=3, the only distinct nonzero magnitudes are 1/2,3/2, giving offsets ±1,±2 and hence two offsets differing by 3. At S=4, the only choices are 1,2, giving offsets ±1,±3 and hence two differing by 4. Such offsets collide at consecutive d, but true heights lie strictly within m of their centers, and here the stronger correction bound two makes the two height sets disjoint at m=5.
- At S=5 the magnitudes 1/2,3/2 work, in either order and with either sign. The two other distinct-magnitude pairs use 5/2; their allowed signed offsets contain two differing by 5, so they fail. There are exactly eight minimal stamps for the arbitrary-slot decoder.

For complementary slots it suffices to fix m=3, s_L=2, s_R=1, with correction (sigma_L+sigma_R)/2. A zero offset cannot recover that correction. At S=1 or 2, the two nonzero offsets have the same magnitude S/2. If their signs are equal, the two equal-slope pairs collide with measured perturbation zero, but have true corrections +1 and −1. If their signs are opposite, corrections +1 and 0 can be chosen with measured perturbations +S and 0, colliding across two consecutive d. This gives the sharp lower scale three. The scaled quotients test a local seam, not the leading prime wall.

## Why these readings can be packed

This is a marked two-route coding problem, not a new assumption of independence of the prime gaps. The [Pisano switching clock](https://github.com/eliottcassidy2000/math/blob/8f03be27050c40855ecb38be5d3d755cdf995c03/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/PISANO_SWITCHING_CLOCK.md) separates a coarse return from a finer marked return; here the nearest quotient is the coarse return and the signed remainder is the mark. The [wedge line-ghost calculation](https://github.com/eliottcassidy2000/math/blob/8f03be27050c40855ecb38be5d3d755cdf995c03/05-knowledge/results/wedge_aliquot_quarter_clock_rh_bit_20261209/THIRTY_NINE_AND_PSEUDODOUBLING.md) motivates looking for collisions when switching to a smaller observer, rather than assuming equal rank preserves the needed observable. The [two-sided three-hub Gram bound](https://github.com/eliottcassidy2000/math/blob/8f03be27050c40855ecb38be5d3d755cdf995c03/05-knowledge/results/moore57_165_three_hub_gram_exclusion_20261210.md) supplies the analogous proof move of bounding the signed cross-terms before using a compressed read: here the perturbation bound 2<5/2 is what leaves disjoint read intervals.
