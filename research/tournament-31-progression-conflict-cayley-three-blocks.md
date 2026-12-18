# Physical progression conflicts split into three 155-vertex Cayley graphs

The [marked-character lower bound of eleven progressions](https://github.com/eliottcassidy2000/math/blob/2c9c4ef22efc1b9736000984fc011980378f5ea9/research/tournament-31-no-eight-progression-placement.md) ignores pair conflicts. Those conflicts have a small explicit model and symmetries that do not extend to the whole reserve.

Write a physical arithmetic progression as (s,k) for the unordered triangle {s−d,s,s+d}, where s∈Z/31 is its midpoint and d=2^k d_0 mod 31 with k∈Z/5. This works because 2 has order five mod 31 and only d up to sign matters. Each progression triangle has a unique midpoint, since two different midpoint equations would give 3(x−y)=0 mod 31. The three choices of d_0 (one from each doubling orbit of undirected distances) partition the 465 progressions into blocks of 155. All three pair distances of a progression lie in its own doubling orbit, so blocks have **no pair conflicts with one another**.

At a vertex (s,k), with d=2^k d_0, the six conflicting progressions are

    (s±d,k),   (s±d/2,k−1),   (s±d,k+1).

To check this list, each physical pair of length d lies in exactly three progression triangles: it can be either short pair, with the midpoint at one of its two endpoints, or the long pair, with the midpoint halfway between them. For the two short pairs of (s,k), the other midpoints are s±d and s±d/2. For the long pair of length 2d, the other midpoints are s±d with new step 2d. This accounts for all six conflicting triangles, with no duplicates.

The group law (s,k)(u,l)=(s+2^k u,k+l) identifies each block with the Cayley graph of Z/31 ⋊ Z/5 with right multipliers

    (±d_0,0), (±d_0/2,−1), (±d_0,1).

The within-layer generators span all translations and the cross-layer generators connect the five layers, so there are exactly three components. The components are isomorphic by rescaling d_0. Each physical pair in a component gives a three-clique of its possible progression triangles. No other graph triangles occur: if three distinct 3-sets pairwise share pairs but lack a common pair, they are three of the four faces on one four-set. After fixing the shared pair as {0,1}, its three possible progression tips are {2,−1,1/2}. For each pair of distinct tips x,y, neither {0,x,y} nor {1,x,y} is a progression, as is checked by testing the three possible midpoints modulo 31. Thus each block has 155 graph triangles, each given by one physical pair.

This yields an exact filter for the next placement search: each chosen progression subset must be independent within each of the three graphs. The copies can be rotated independently when checking conflicts alone, but the marked charge and the legal-triangle completion use the same actual positions and do not generally respect those independent rotations. In particular the [whole reserve has translations only](https://github.com/eliottcassidy2000/math/blob/64e034052524c7c60357b85ed38e0f6f44eb5157/research/tournament-31-physical-reserve-translation-only.md). No placement at eleven is claimed.
