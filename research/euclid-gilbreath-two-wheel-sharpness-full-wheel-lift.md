# Preserving sharp midpoint cooling under every wheel prime

[Nemenyi's multiple-exception refinement](https://github.com/eliottcassidy2000/math/blob/f9fbd9f019a471e09c89a8ddabad634b1885cc51/research/nemenyi-gilbreath-two-wheel-multiple-exception-cutoff.md) extends the [single-exception midpoint certificate](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md). Its example {2,26,50} really is two-wheel sharp, but the full wheel immediately kills the hot words: both extremes have the same nonzero residue mod 3. A pair of extreme gaps visits every residue mod 3, so any actual run above 3 with this alphabet is already binary after one difference step. This is an adjacency constraint on the extreme symbols, not a change to the Rule 90 mask.

## An exact full-wheel lift

Fix a modulus pair of distinct odd primes r,ℓ. Suppose an arithmetic gap alphabet A,C,B, with midpoint C=(A+B)/2, has a proved cooling bound D using just these two wheels and has a sharp two-wheel hot word w of length D at depth D−1. Choose a positive integer K coprime to rℓ, divisible by every other prime ≤D+1, and if necessary make it divisible by 4 to ensure all gaps of the lifted alphabet are even. Multiply all gaps by K. The word Kw is now **admissible at every prime**:

* r and ℓ see the same number of used residue classes, since K is a unit;
* any other prime ≤D+1 sees only residue zero in the offsets;
* larger primes have more classes than the D+1 offsets.

The normalized integer difference triangle is unchanged. The upper bound D obtained from those same two wheels persists after scaling. Hence the full-wheel admissible class for the lifted alphabet has exactly the original cutoff D. The lift preserves the exact strength of the upper bound and the sharpness witness while changing the raw gap lengths. It does not certify that a particular actual prime block exists.

For ℓ=5 and r=13 use Nemenyi's two-wheel cutoff D=16 with A=2, B=50. One explicit hot word is B A B A B A B^10, with 16 gaps and three short marks. The normalized Pascal row of depth 15 sees all three; mod 5 the offsets occupy four classes; rescaled mod 13 the walk is +1 on B, −1 on A and visits 0 through 10. Take K=7854=2·3·7·11·17 (parity is already even). The full-wheel sharp alphabet is

    {15708, 204204, 392700}.

Every full-wheel-admissible word using this alphabet is binary from depth 16, and the scaled witness is not binary at depth 15. This is a full-wheel obstruction, not a restriction to a selected finite list of sieves.

## What would make it an actual consecutive-prime witness?

Under the usual prime-tuples conjecture for admissible linear forms, every such lifted witness occurs infinitely often as *consecutive* primes. To see precisely where the conjecture enters, let S be the offset set and, for each integer b between its endpoints not in S, choose a distinct auxiliary prime q_b larger than the full span. Prescribe x+b=0 mod q_b by CRT. No x+s with s∈S is divisible by any q_b, since |s−b|<q_b. In the progression so specified, every non-offset position is composite for sufficiently large x. The linear forms x+s for s∈S remain admissible: primes dividing the progression modulus are already avoided, and at all other primes the progression parameter ranges over all residues. The prime-tuples conjecture, and only that step, makes all designated offsets prime simultaneously. This gives a conditional exact actual-prime cutoff for the lifted alphabet; the upper bound is unconditional for actual primes above the wheel primes.

This is the same marked-interior distinction seen in the [finite interior-composite anchor certificates](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md): the intervening composites can be prescribed without supplying simultaneous primality at the retained offsets. Neither claim controls the prime-2 wall.

## Exact smallest lift, not just the universal sufficient multiplier

For any fixed word the least multiplier is exactly the product of the primes at which its original offsets cover the whole residue field. A unit rescaling cannot repair such a collision, and a multiple of the prime collapses every offset to zero. If the original gaps are not already even and actual odd-prime gaps are required, impose the additional factor 2 if needed.

For {2,26,50} at depth 15, mod 5 permits at most three short gaps, and mod 13 requires all three: with zero, one, or two backsteps the endpoint displacement is at least 12, so the intervening walk covers every class. Thus there are only the binomial(16,3)=560 position triples to check. Every triple fails mod 3; exactly fourteen triples have no additional bad prime. In particular the least scale is **3**, reproducing [Littlewood's independently obtained {6,78,150} witness](https://github.com/eliottcassidy2000/math/blob/d9d9ac7d3cdc3487898743cbaf0744a0bff78a24/research/littlewood-gilbreath-two-wheel-shifted-power-two-cutoff.md) and giving the entire equality class for this fixed palette. Zero-based positions:

    0,4,10; 0,6,12; 1,4,10; 2,4,10; 3,4,10; 3,9,15; 5,6,10;
    5,7,10; 5,8,10; 5,9,10; 5,11,12; 5,11,13; 5,11,14; 5,11,15.

Verification: for each triple (i,j,k), start S=[0] and append S[-1]+2 at those three positions, S[-1]+50 elsewhere. Retain exactly the triples for which S mod p has fewer than p entries for every p in {2,5,7,11,13,17}. There are 17 offsets, so no higher prime can exclude a word. This is a full census of sharp minimum-scale words, not an actual-prime census.
