# Equal-pair-sum supports in the third-moment Gilbreath test

[Cauchy's Rule 126 energy count](https://github.com/eliottcassidy2000/math/blob/2c2b5f1d0106dbec9f017a72893c00bf8374bb94/research/cauchy-rule126-additive-energy-and-all-stride-triples.md) suggests selecting four addresses by an actual additive relation, not merely by cardinality. Do this for the [Gilbreath third-moment support bank](https://github.com/eliottcassidy2000/math/blob/aa1737dd9bb9cb2cbea9457466894918a4d88a1d/research/gilbreath-width-ten-third-moment-four-position-supports.md), with the first two labels and endpoint pinned. This concerns physical positions in the tape, not sums of the prime labels themselves.

At width Q+2 for Q=2^j≥4, take a four-position support a<b<c<d with a+d=b+c. There are exactly
```
5(Q−2)(Q−4)/24
```
such supports whose primitive even moment change can be visible in the apex mod 4 on a common sign sheet. The positions have equal outer gaps, say (s,t,s). The complete condition is d=Q and v₂(t)≤v₂(s)+1.

**Proof.** Equal gap moments 0–3 with the endpoints fixed mean the top perturbation has zero moments of degrees 0,1,2. Reflection exchanges the first and last weights and the middle pair; the unique primitive vector on four symmetric positions, up to overall sign, is
```
(−t, t+2s, −t−2s, t)/gcd(t,2s).
```
This follows from the interpolation denominators, or by antisymmetry and checking the first moment. The permitted perturbation is even, so only the mod-two reduction of the apex coefficient matters; it is row Q+1 of Pascal, whose odd positions are 0,1,Q,Q+1. Of these, only Q can move. It has to be d. Its weight is odd exactly when v₂(t)≤v₂(s)+1. This also suffices for a mod-four change on synthetic integer tapes by the [strict comparison collar construction](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md#physical-realization-in-the-integer-model); it imposes neither exact values 1,3 nor primality.

Since a≥2, the integer pair s,t is positive with 2s+t≤Q−2, giving (Q/2−2)(Q/2−1) choices. Subtract the ones with t divisible by 2^(v₂(s)+2). For valuation h=v₂(s), write s=2^h(2u+1), t=2^(h+2)v. The forbidden pairs then have u≥0,v≥1 and u+v≤2^(j−h−2)−1. Summing over h=0,…,j−2 gives Q²/24−Q/4+1/3 forbidden pairs. Subtraction proves the formula. The first counts for Q=4,8,16,32 are 0,5,35,175.

**Actual-prime boundary at width ten.** The five symmetric supports at Q=8 are exactly the five supports realized by terminal 233 in the complete prime census linked above. Their least terminals are 151, 173, 179, 223, 233. In particular the global minimum 151 uses the equal-sum positions 4,5,7,8 and the primitive ratio 1:−2:2:−1. The other nine parity-eligible four-slot supports had no hit in that finite range. No larger-terminal exclusion or consecutive-prime result follows.
