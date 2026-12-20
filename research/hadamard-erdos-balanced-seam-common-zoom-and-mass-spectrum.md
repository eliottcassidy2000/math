# Fully balanced dyadic seams share one exact conditional zoom

The [balanced-seam language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) is sparse but contains two different types of repetition. Their location and mass can vary; the conditional zoom does not. Throughout, use the nonempty noninteger fully balanced seams of the four-label reference law. Write m for minimal depth, k≥2 for the additional zoom depth, and F,G for the [seam and origin probability profiles](https://github.com/eliottcassidy2000/math/blob/9dd1d10ebd3c842040a67e31a7ad8c93de9b3cb9/research/erdos-omission-four-label-all-dyadic-seam-two-profile-law.md).

## Exact shape and scale

Every accepted compressed prefix is of the form (V,2V/3,0) with V>0, because immediately before the last switch the state is (0,V,V/6). Applying the original two bit matrices, reflecting the left side, and evaluating the two profile columns gives
`a_left=a_right=4V` and `b_left=b_right=56V/3` regardless of the final bit of the common prefix. Specifically, in either last-bit orientation the common b-column is (16,4,0); the reflected-left and right a-columns are (0,6,0) and (4,0,4) in some order. Thus at absolute depth h=m+k either side has unnormalized rescaled measure

```
(91/54) ρ (3/4)^h [ F + (81/182)(2/3)^k G ],   ρ = V/6^m.
```

Divide by total mass to obtain the conditional profile. It depends only on k, not on the seam or even m. It is never exactly F at finite k. Its total variation distance from F is exactly η/(1+η) times TV(G,F), where η=(81/182)(2/3)^k; the half-cell probabilities of F and G differ, so this distance is positive. The integer seam at 1 is different: it has pure F at all the zooms in this range.

## Amplitude multiset

At m=4 only the double amplitude below occurs. For m≥5 the full multiset of ρ is

```
1/54                                  twice,
(1/81)(2/3)^i       i=0,…,m−5         once each,
(1/486)(2/3)^i      i=0,…,m−6         once each (empty at m=5).
```

To see this, on the two words A^j B with starting row (0,4,4) or (0,4,0), use V=4·6^j and j=m−3. On A^i B A^j B with starting row (4,0,0), the initial repeats and switch produce v=4^(i+2), and the j repeats give V=4^(i+2)6^j with j=m−4−i. The last family starts at (0,4,0), spends an extra B to enter (4,0,0), and has j=m−5−i instead. The ratio of the heads of the two ladders is 6, not an integer power of 3/2, so the ladders never collide. Both lie below 1/54. Consequently the two repeated-run seams give the *only* distinct pair at a common minimal depth with identical unnormalized zoom measures. Across different minimal depths a common absolute zoom h cannot make both coefficients coincide: their ratio determines k, hence m, since F and G are distinct probability measures.

A uniform choice among balanced seams of exact depth m has ρ→0 in probability. A choice weighted by the mass at any common relative zoom instead selects amplitudes in proportion to ρ; the limiting probabilities of the double-head group, the first ladder, and the second ladder are 6/13, 6/13, 1/13. The two ladder depths i each have the geometric law (1/3)(2/3)^i conditional on their group. These follow by summing the two geometric series: the limiting total of the amplitudes is 13/162.

Replayed directly with the six-state bit matrices for every interior noninteger grid seam through minimal depth 15 (145 positive balanced seams); the exact two profile coefficients and the amplitude multiset matched. This is an omission-host reference result, not a resolution of either unrestricted Erdős problem.
