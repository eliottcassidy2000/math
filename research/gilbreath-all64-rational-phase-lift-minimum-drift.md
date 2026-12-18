# Every legal depth-six affine mask realizes every nonzero rational phase

The [least-drift formula for masks 23 and 232](https://github.com/eliottcassidy2000/math/blob/572182fe2ac12eb611305b61dd380e9575fba742/research/gilbreath-rational-phase-always-lifts-and-intermediate-frontier.md) extends to **all 64 legal masks**, without limiting the initial height. The key is to retain the small flat-wheel pattern of the specified mask, not just its quadratic discriminants.

Fix a legal mask b of length eight, its weight w and prefix counts s_r, and a nonzero reduced phase D=a/c with c>0. Let B_D consist of primes p≥7 not dividing c for which there is no simultaneous nonsquare translation of the shifts r(r−8)+(2wr−16s_r)D. This is finite, and can be computed through 600000 by the [uniform eight-shift Weil bound](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md). Define the forced prime set R to be primes dividing 30c together with B_D. Call p in {3,5,7} saturated for this mask if the eight residues 8s_r−rw fill F_p.

The least possible positive scale j, with h=cj and δ=aj, is exactly the lcm of:
* 2;
* each prime in R not dividing c;
* each saturated p in R∩{3,5,7} not dividing a.

Indeed even drift and even gaps force j even, by gcd(a,c)=1. The cited short prime caps force 30|h; each quadratic-bad prime must enter the drift, giving the second list. At an odd prime dividing h, the total block advance B=8U+wδ must vanish or its repeated starts fill the field. Once B=0, the eight prefix offsets are δ(8s_r−rw)/8, so they occupy the whole field exactly when the mask is saturated and δ is a p-unit. No odd prime ≥11 can be saturated, since only eight offsets are read. This gives the third list. Primes introduced by the formula for j all lie in R, apart from 2 which is already there; it never accidentally introduces an extra odd flat constraint.

For sufficiency, fix this j and prescribe U≡−wδ/8 modulo the odd radical of h. Require U even and choose it sufficiently large that both U and U+δ are positive. CRT gives such U, and the preceding flat analysis proves those wheels admissible. At other primes the quadratic phase test passes by construction. This also gives the least peak at this chosen drift by taking the smallest U in that progression satisfying the positivity requirements. Larger drifts may permit smaller peaks; no global frontier is asserted for a fixed rational phase.

Exact small-mask census: all 64 masks are saturated at 3; of these, 32 saturate neither 5 nor 7, 16 additionally saturate 5 only, and 16 saturate both 5 and 7. The test can be reproduced by forming the eight residues above; for example masks 23 and 43 both lie in the first group. This is about wheel admissibility of all finite prefixes, not occurrence of actual prime sequences.
