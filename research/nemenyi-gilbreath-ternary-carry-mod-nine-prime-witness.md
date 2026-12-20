# A single ternary Pascal carry changes an actual-prime depth-eight apex

In the [odd-base fold register](https://github.com/eliottcassidy2000/math/blob/da03129b1104db8818598419bb8bb8b976b49a98/research/nemenyi-gilbreath-odd-base-pascal-ledger-carry-parity.md), base 3 at depth 8 has 27 zero-carry and nine one-carry slots. A single one-carry slot can change on actual consecutive primes while the mod-9 prime marks, span, linear term, and upgraded zero-carry fold sum stay fixed.

## Global minimum: span 54 attained

The shape lower bound below is attained on actual consecutive primes. The shorter certificates are

    1691284997, 1691284999, 1691285021, 1691285023, 1691285027, 1691285033, 1691285039, 1691285041, 1691285047, 1691285051
    750565217, 750565237, 750565241, 750565243, 750565247, 750565253, 750565259, 750565261, 750565267, 750565271

They match at residues (2,4,8,1,5,2,8,1,7,2) modulo 9. Their tuples (L,S_0,S_1,apex) are (−123,50,4,1) and (−42,−22,15,4). Thus L mod 9 is 3 for both, S_0 mod 9 is 5 for both, and the only differing one-carry fold residue is at (4,1), changing from 2 to 1. After aligning starts, the lists differ by moving the first interior prime from offset 2 to offset 20. Trial division of every odd integer in each full interval gives exactly the displayed primes. The lower certificate below therefore proves **54 is the global minimum**, even under the stronger one-slot requirement.

The witness search used the twenty candidate words below, rather than scanning every prime up to the larger start. For each word, form all its starting residue classes modulo the product of primes through 23 by iteratively lifting permitted residues. Reject a class if any chosen offset becomes zero modulo the current prime. Test only starts in those classes, checking actual primality and ruling out every skipped prime. The two successful shapes have the same starting residue 2 mod 9. The wheel is solely a search accelerator for these witnesses; the proof of the lower bound did not assume that small primes characterize primality.

## Earlier span-66 witness

    541483, 541507, 541511, 541523, 541529, 541531, 541537, 541543, 541547, 541549
    603853, 603859, 603881, 603893, 603899, 603901, 603907, 603913, 603917, 603919

Trial division of every odd site through each closed interval gives exactly these lists. Both span 66, with common residues modulo 9 of (7,4,8,2,8,1,7,4,8,1).

Starting with the top row g of half-gaps, put f_(t,i)=max(0, a_(t,i)−a_(t,i+1)), where a is the iterated absolute-difference array. Binomial weights at row t use m=7−t. Write S_v for the signed sum of f against the unit parts (-1)^(m−i) binom(m,i)/3^v at slots of valuation v. Exactly

    apex = L + 2 S_0 + 6 S_1,    L=(D^8g)_0.

The integer tuples (L,S_0,S_1,apex) are (-33,42,-8,3) and (-114,87,-10,0). Thus L mod 9 is 3 in both, and S_0 mod 9 is 6 in both. The nine one-carry fold residues in row-major order are (3,0,1,1,2,0,0,0,0) and (3,0,2,1,2,0,0,0,0), with entries understood modulo 3. Only slot (1,1) changes; the leading entry 3 is zero in both. The other one-slot example through two million changes (4,2) at span 112, with starts 678649 and 1333687 and apices 4 and 1. The remaining seven slots had no individual match in that finite scan. These are interior windows, not counterexamples at the prime-2 wall.

## What is sharp at small spans

A sieve of all odd primes through 2,000,000 gives 148,923 ten-prime windows; span 66 is the minimum observed match, even without requiring all but one of the one-carry residues to agree. A separate finite shape census proves an unconditional lower bound of **54** for any match anywhere. At span 54 there are exactly ten pairs of shapes passing the prime admissibility test and the residue/ledger tests. None of these twenty shapes appeared through 80,000,000; the targeted search in the first section reaches beyond this initial scan and closes the bound.

For reproduction, represent a shape by ten increasing half-offsets x=(0,x_1,…,x_8,N). Its physical span is 2N. For every N≤27, enumerate the eight interior choices. Discard any shape using every residue modulo one of 3,5,7,11 (scaling by 2 does not change the test); retain the actual exceptional shapes beginning at 3,5,7,11 even if they fail it. For two shapes with the same N to match mod-9 marks, their starts must have the same residue modulo 9 and their half-offset residue words x mod 9 must agree, since 2 is a unit. Group by the key (x mod 9, L mod 9, S_0 mod 9), computing the integer ledger directly from successive half-offset gaps. Look for different S_1 mod 3 in a key. No key collides through N=26, and at N=27 there are 7,196 wheel shapes and ten unordered mismatching pairs. For the bounded prime scans, use the same key with physical prime residues replacing the half-offset residues and group also by physical span. The 80-million test only needs a lookup of the twenty targeted gap words in consecutive ten-prime windows of span 54.

For example, one of the ten span-54 pairs has these half-offsets:

    0,1,3,6,7,12,13,15,16,27
    0,1,3,6,7,12,13,15,25,27

Their unit-parts ledger gives apices 4 and 1; they differ by position 8 alone, a move of 18 in physical coordinates. Their mod-3 marks agree, so the restrictions from prime 3 permit the same starting class modulo 9. Both shapes are all-prime admissible: the test checks primes at most 11 and ten sites cannot cover all classes at any prime greater than 11. Under the usual prime-tuple conjecture each shape can be realized consecutively in an arithmetic progression with that common start mod 9: force every omitted interior site composite with a different fresh prime larger than the span, using CRT. Those fresh primes divide no selected linear form on the progression, and the unchanged small-prime omissions ensure admissibility. This would give infinitely many realizations of that particular example; the unconditional span-54 certificates at the top already prove the numerical minimum.
