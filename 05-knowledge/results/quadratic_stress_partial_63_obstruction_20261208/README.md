# The rational three-cycle inside the stress comparator, and why it stops short of 63

This extends the [five-site Neményi 11-to-5 construction](../nemenyi_five_eleven_deletion_20261208/README.md), the [Moon flags and angular cuts](https://github.com/eliottcassidy2000/math/commit/b9e10b2aed1db31280a94815e4e941eea32cb966), and the [quadratic 8→4→3 audit](https://github.com/eliottcassidy2000/math/commit/917c974679e21269b8fc6bb6332e7ba527955584), which correctly distinguished the old metagraph fibre shapes from the quadratic ones. We use the same local fixed-net stress normal form as that work, not a global uniqueness assertion for rational dynamical systems.

## Two exact stress arrangements

Use Z(z)=(2/3)z^(3/2) on the upper half-plane, so the complex deviator is q=zλ for real normalized amplitude λ. On the previous amplitude λ=2|z|²−3, the five sites z=2+i,1+i,i,−1+i,−2+i gave (7,1,−1,1,7). The missing absolute value 5 from the scaled quadratic orbit can be added **without changing the field or the net**. Insert the two rational sites z=±8/5+6i/5. Their squared radii are 4, so their amplitudes are 5, and the increasing angular order places them between the 7 and 1 on each wing:

    (7,5,1,−1,1,5,7).

These are seven distinct sites, even when amplitudes repeat. The signs give the cyclic blow-up C₃[TT₃,TT₃,1]. The proved singleton-switch formula H=2+(2^a−1)(2^b−1) gives 51 paths. Delete any exterior site: the lengths become 2 and 3, giving 23. Delete the middle: H=1. Thus the deletion sum becomes 139, rather than the old 21. Conversely the old 11-path geometry is recovered by deleting both new sites. This uses the magnitudes {1,5,7}, not a claim that the original stress law generates the signed cycle as time dynamics.

For a literal realization of the signed integer map G(t)=(t²−29)/4, reprogram the amplitude to λ_G=(|z|²−30)/4 while keeping the same regular isothermal net. On the line z=t+i the sample amplitude is exactly G(t); equivalently λ_G=(λ−57)/8 for the first field. The readout is an affine calibration of the amplitude, not a conjugacy of physical stress evolution. At t=(7,5,3,1,−1,−3,−5,−7) the amplitudes are

    (5,−1,−5,−7,−7,−5,−1,5).

The even function identifies four pairs, and the exact image sets have sizes 8→4→3. The map on the final set is −7→5→−1→−7, the fourfold scaling of x↦x²−29/16. Every odd integer outside these eight labels escapes, since G(t)>|t| when |t|≥9. The stress tournament does not merge equal amplitudes: the rays of z remain marked. Its sign blocks are 1,6,1, hence the outer seam around a transitive six-vertex core, with H=65=1+2⁶. This is a literal comparison between the earlier quadratic fibre fold and a stress tournament. They share the data but forget different coordinates.

## Why the arithmetic-progression orbit is rigid

Let a>0, d>0. If a centered quadratic f(x)=a x²+b cycles the three distinct points s−d,s,s+d, the only possible order is low→high→middle→low. Indeed either orientation requires f(s+d)−f(s−d)=−d, giving as=−1/4. Subtracting f(s−d) from f(s) then gives a(2s−d) which must be −2 or +1 after dividing by d; its sign forces −2. Thus ad=3/2 and b=−29/(16a). Conversely these equations give the three-cycle. The apparent \{-7,-1,5\} coincidence is an affine scaling of the unique positive-leading centered quadratic with an arithmetic-progression three-cycle, not uniqueness among all rational three-cycles. The original \{-1,1,7\} signed amplitude levels are not an arithmetic progression, and cannot be matched to it by an affine relabeling of the three distinct values.

## An obstruction for the entire angular comparator, not just one sign line

A finite comparator of nonzero nonparallel plane vectors is exactly a cut of a transitive tournament: choose an open half-plane with no boundary rays, flip each ray that lies outside it, and sort the resulting rays. Undoing the flips reverses the cut. Conversely any ordered sign word occurs in the *one fixed* stress field λ=2|z|²−3 on the upper half-plane. Pick distinct rational rays in angular order; along each choose a positive rational scale inside or outside the zero circle as requested. This makes the prescribed sign word without moving the isothermal net. There is no assumption that the sample sites must be collinear.

In particular **no tournament made by this comparator has 63 Hamiltonian paths, in any order**. Proof: a nontransitive comparator has a directed triangle. Its three cyclic angular gaps are all less than π, and every superset of those three still has that property. So each superset has a canonical directed cycle in angular order. If n≥9, there are 2^(n−4) odd-cardinality supersets, giving at least 1+2^(n−3)≥65 Hamiltonian paths by the nonnegative odd-cycle packing expansion. For n≤8 the replay examines every cut word of a totally ordered set, modulo global sign (255 words total). The full angular spectrum through 63 is

    1,3,5,9,11,15,17,23,33,41,45,47,51.

This is an all-order result for the comparator, not a new obstruction for general tournaments. It omits 63 even though 63 is realizable in the full tournament spectrum (the six-vertex Mersenne fan gives the old example). Note that the generic five-site angular model sees 15 as well; the older five-site collinear restriction sees only 1,9,11.

The constructive implication is fairly strict: adjusting amplitude coefficients, moving arbitrary sites in the net, or adding more angular sample points is not enough to reopen 63. To keep stress as an engineering analogy for Chan–Pak, the next reader must use more than the determinant sign of one pair of plane vectors, for example retain a marked multi-site response with higher-order contacts. Equal angular information is not equal physical continuation information.

Sources: [original Neményi inverse stress paper](https://doi.org/10.1002/zamm.19330130506), [Rédei–Berge odd-cycle expansion](https://arxiv.org/abs/2307.05569), and [Poonen's rational preperiodic-point background](https://doi.org/10.1090/mcom/3883). Run replay.js to reproduce the finite angular spectrum, stress counts, and quadratic fold.
