# The last append that first cools a named Gilbreath site

This extends [Hardy's one-site mod-4 witness](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md). In the following model the next positive integer half-gap h is a free query. This is not a claim that every such h comes from the next prime.

Given a finite nonnegative integer front x_0,...,x_(w−1), set y_0=h and y_(i+1)=|y_i−x_i|. The report C(h) is the least i with x_i≥2 and y_(i+1)≤1, or “none” if there is no such i. Write S_i for the ordinary prefix sum x_0+...+x_i. Then
```
i occurs as a report  iff  x_i is hot (≥2),
max {h≥1 : C(h)=i} = S_i+1                         for every hot i.
```
At h=S_i+1 no fold up through i reverses the running subtraction. For j<i the output is 1+S_i−S_j, at least 3 because x_i≥2. At i the output is exactly 1, so i is the first cooling. For h>S_i+1 the same nonreversed computation gives output at i at least 2, so i cannot be reported. This is a global upper-endpoint fact even if a site's report set has holes below it.

## An exact recovery result, and what it does not say

The full labeled response C determines the hot set and the prefix sum at each hot site via the upper endpoints. Given the parity **only at the cold positions**, it determines the entire front: a cold site's exact value is its bit, and subtraction of the two consecutive hot prefix sums and the intervening cold values gives the intervening hot height. The first hot height uses its prefix from the beginning; trailing cold sites are already known.

Without the cold bits this fails, even with a common hot mask and common last value. The short cores (1,2) and (0,3) both first report the second site exactly when incoming h is 2,3,4. Prepend a common positive height M≥2 and append a common cold 1 to preserve the alias, with the report labels shifted and the same first value, last value and hot mask. These extended rows can each be realized by positive integer half-gap tapes: their first entry is positive and they have no adjacent zeros, so backward replacement by adjacent sums gives a strictly positive predecessor, after which the same inverse applies until empty. This example does not assert matching parity.

In particular a pair differing at one hot site, with both values hot, has a certified separating query: take h equal to the larger prefix sum at that site plus one. All earlier values are equal, and both walks remain on their subtraction branches through that site. The row with the larger hot value cools there; the other cannot. Another exact consequence is that the largest h that distinguishes the two first-cooling maps is the larger upper endpoint of the last hot site, because the two tails of the query domain start their “none” regimes at distinct endpoints.

## Omission witness at 2339

For the two histories in Hardy's note, both have six hot sites, with last hot site at depth 7. Its largest reportable h is 22 in the first history and 26 in the second. Testing the 26 candidates gives exactly 18 distinguishing positive half-gaps:
```
1, 5, 6, 8, 9, 13, 14, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26.
```
The natural next prime 2341 supplies h=1. The largest synthetic separator h=26 would give 2391, which is composite. The certificate is therefore about the information content of an append-response oracle, not the set of admissible prime appends. Replay: construct the two fronts by the exact recurrence in Hardy's note and scan h=1 through 26; for h>26 the upper-endpoint theorem certifies agreement (no cooling in either row). This separates the mechanism from the older [signed chord first-hit phase count](https://github.com/eliottcassidy2000/math/blob/153649f52479951b6f14822ea4c3daea2b20a1ab/research/heraclitus-pell-chord-exact-phase-descent-denominator.md): here the extreme queries travel entirely on the affine subtraction branch, and no orbit entry or prime-gap theorem follows.
