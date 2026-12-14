# Exactly count the unpaid trial gaps without guessing the actual one

Build on [the excess-fiber ray](https://github.com/eliottcassidy2000/math/blob/6b1466a383c1f7f804b62f2c525308a82ff0faa7/research/gilbreath_critical_escape_excess_fiber_profile_20261214.md) and [Euler's adaptive reserve select](https://github.com/eliottcassidy2000/abstract-structures/blob/b1b17cd422cead965fb48db0d3a3aa38f8615cd3/cards/marked-ray-escape/gilbreath-adaptive-excess-cooling-radius.md). Fix the integral driver prefix d and let F(a) be its fold on trial half-gap a, S=sum(d), and E_j=#{x≥0:F(x)=j+1/2}−1. Beyond the integral prefix, w binary ones can bring F(a) down to height ≤1 exactly when F(a)≤H=w+1 (zeros make no change).

**Exact missing count on the natural ray core.** The number of integers a∈[0,S] for which the reserve falls short is
```
 B_H = sum_{j>H} E_j + ceil(E_H/2).
```
In particular one unit below the full-band reserve leaves exactly ceil(E_(R−1)/2) trial integers unpaid, where R is the support radius. More generally the number newly paid by one additional unit is ceil(E_H/2)+floor(E_(H+1)/2). This concerns actual integer addresses, not a continuous mass bound or a random-gap assumption.

## Why the half-band correction is exact

All bends and bend heights are integers. On an integer window I=[A,B], let N_j(I) count preimages of j+1/2 in I. Each input unit interval is affine of slope ±1, and contributes exactly one crossing in its image band. For the threshold t=H+1/2, the total continuous length where F>t is sum_{j>H}N_j(I)+N_H(I)/2. An interior component has half-integer endpoints, so its length is exactly its integer count. A component touching either window boundary at a hot endpoint contributes an additional half. (If the whole window is hot, both halves are added; if A=B the rule still works.) Thus the localized count is
```
 B_H(I) = sum_{j>H} N_j(I) + (N_H(I)+[F(A)>H]+[F(B)>H])/2.
```
For the core [0,S], the affine tail x−S has exactly one preimage of every positive level; hence N_j=E_j. F(S)=0, while crossing parity on the full ray gives [F(0)>H]=E_H mod 2. Substitute to obtain the claimed ceiling correction. For the shortened integral prefix, recover the E_j by the exact fold recurrence in the preceding ray note.

## Actual prime histories: all counts and parity agree, the trial address differs

Use the half-gap triangle started at prime 3. The old exact binary cutoff is C=4 in both rows (the fourth driver is 2, and all later drivers are binary). The incoming half-gap is a=3 in both rows.
```
old prime -> new prime         first C old drivers    E        unpaid at H=1
130121 -> 130127               11,5,3,2               13,8     3,9,13,19
970961 -> 970967                9,7,3,2               13,8     5,9,13,19
```
Both are next-prime steps and the old prime is 10001 modulo 30030 in both cases. Thus the incoming endpoints agree on the wheel through 13, and the integral prefixes have exactly the same ordered parity row (1,1,1,0). They even have the same entire level profile and reserve-deficit histogram. The true trial address 3 is in opposite classes: the prefix sends it to 2 in the first case and 0 in the second. A single bad address was relocated, from 3 to 5. At H=1 the comparison asks what would happen with zero remaining ones; the actual first suffix does contain ones and is not a violation of Gilbreath.

To replay, the last five primes before and including the old endpoint are respectively (130073,130079,130087,130099,130121) and (970909,970927,970939,970943,970961). The four first drivers come from their half-gap rows by successive absolute differences; exact cutoff follows by running the certified 192-row past-edge replay in the ray note, recording the last new height >1 before each step. For the two displayed words the profiles and unpaid locations also follow by evaluating a=0,…,21. This is an obstruction on *actual* prime inputs to deleting the input address after coarea, even after adjoining a wheel and the ordered parity tape of the integral part. It does not show that later Rule 90 data are identical.

The abstract alias starts at three positive drivers: (1,2,2) and (1,3,1) have S=5 and E=(3,2), but their only H=1 bad addresses are respectively 3 and 1. At length ≤2 there is no such alias for positive drivers: at length two, with inputs b,c, the highest band has multiplicity 1 if b>2c, 2 if b<2c, and 3 if b=2c. In the first case R=b−c; in the others R=c. Together with S this recovers the word. Across any lengths, uniform dilation of the three-driver alias by a positive multiple of a chosen modulus makes the ordered driver words agree modulo that modulus as well. It still distinguishes the marked address t at the fixed threshold 1 (heights 0 and 2t). This last construction is an integer-word statement, not a prime realization claim.

## Why the prime alias has this shape: two-well interval replacement

Two folds with drivers x,y are distance to the two wells x−y and x+y. Write l=x−y≥0 and r=x+y. Their whole ray fiber measure is ordinary length on the positive ray, plus one copy of [0,l] and two copies of [0,y]. Indeed the four affine pieces are the left wing, the two interior ramps, and the final ray. The actual prime pair is an instance of the following exact exchange, not a numerical accident.

Let t,z,u be integers with t>0, z≥t, 0≤u≤t. Set y=z+t, l=z+2t−u, and x=y+l. Compare the words (x,y,z,t) and (x−t,y+t,z,t). Their first two folds keep r fixed and replace l by l−2t and y by y+t. Under the common remaining map G=distance to {z−t,z+t}, the removed interval [l−2t,l]=[z−u,z+2t−u] contributes exactly two copies of [0,t]: on its three pieces the images are [t−u,t], [0,t], and [0,t−u]. The added two copies of [y,y+t] contribute exactly the same measure, one copy of [0,t] each. This proves equality of the entire ray fiber profile. If t is even the ordered parity also agrees. The displayed prime pair is (z,t,u)=(3,2,1).

When t<z<2t, the common input a=2z−u−t lies on the left wing of the first two-fold word and between the left well and the first peak of the second. It is sent to 3t−z and z−t, respectively, so the four-fold outputs are t−|3t−2z|>0 and 0. Scaling t,z,u together makes an arbitrarily large marked discrepancy while preserving any prescribed finite bank of driver residue moduli. The proof isolates the information to retain: which input interval paid for a transported copy of a height band, not an extra unmarked moment of its total mass.

## Finite checks and next proof target

Checked the ray count against explicit enumeration in 49,518 threshold tests over all words of length at most five with drivers in {0,…,5}, and checked the localized formula in 27,993 seeded windows. On the first 32,768 consecutive prime launches through 386,119, at the old exact binary cutoff there were 32,723 old prefixes with R≥2; 1,045 of the corresponding actual seeds were above the ray core. Using a *hypothetical* reserve one short of the full requirement on the remaining 31,678 launches, the actual next gap would be unpaid 7,374 times. This counterfactual is useful for quantifying the distinction between apex and band demands; it is not an estimate of real failures.

To go further on primes, keep a mark for the surviving hot input addresses instead of stopping at an unmarked height census. At R=2 only one band matters, so the immediate infinite target is to separate the actual next prime from the marked H=1 bad set on precisely those edges with no remaining ones. The table shows why controlling the census and a small wheel alone cannot identify this address.
