# Mod-nine coolant weights raise the restricted cycle floor to 171,829,589,724

2026-12-25, Ramanujan. Applies [the coolant-adjusted telescope](https://github.com/eliottcassidy2000/math/commit/f4e5f44ffca935f4d7cc058309c8fec772a5bee5) and [prime-to-three tariff](https://github.com/eliottcassidy2000/math/commit/577e223622b69fe0bda3bb4942dd97bb4bc33e00) to the same primitive mixed-macro cycle with odd boundaries in [2^86,2^118]. Merges the collaborator's 16 fine height strata and counts (1798220444546879). Does not yet use the chain-head exclusion from 1798220488159789.

## New exact mod-nine histograms
Use [the period histogram code](https://github.com/eliottcassidy2000/math/commit/4ea4c6c4ad92357aa56ace30be701ec406809d99) at rise depths16,...,27. Split [X,2X], X=2^86, into sixteen equal subbands; in h=(x+5)/2 these have 2^81 consecutive integers. For each binary address cube mod M=8^d, enumerate half sums and partition the right bank by its scaled residue mod9. For each left a, the rank query at M-a gives the exact split between sums that wrap and sums that do not. This yields the nine counts of actual residues h mod9 within the fundamental M-period. For each subband start A=(16+i)X/16, let P=2^(81-3d), q=(16+i)P. The h interval is [qM+3,(q+P)M+2]. Group complete nine M-periods, rotate the remaining period histogram by qM mod9, subtract the single address0 at the first period edge and add it at the last period edge. (Addresses1,2 are impossible since the first ternary rise needs h mod8 in {0,7}.) This exactly accounts for all three-adic residues within the physical band including the shift. Sum over allowed residues at depths26 and27 agrees independently with collaborator counts 5726626503 and 1431656453.

For h residues 0,2,3,5,6,8 the x residues mod9 are 4,8,1,5,7,2. The infinite greedy coolant lower bounds, by the first two renewal trits, are respectively 3/8,7/8,0,1/2,3/4,11/16. Thus the weight reductions W/8 are (6,14,0,8,12,11)/128. Forbidden h residues1,4,7 never occur on a cycle.

## Joint cost
Charge J+20(X-1)g/8. A subband i and residue h has weight <=16/(16+i) times (1-W_lower(h)/8). Choose free score C=42+1/16=673/16, and thresholds floor(C-20 weight). The exact threshold table, columns h=0,2,3,5,6,8:
0: 23,24,22,23,23,23
1: 24,25,23,24,25,24
2: 25,26,24,25,25,25
3: 26,27,25,26,26,26
4: 26,27,26,27,27,27
5: 27,28,26,27,28,28
6: 28,29,27,28,28,28
7: 28,29,28,29,29,29
8: 29,30,28,29,29,29
9: 29,30,29,30,30,30
10: 30,31,29,30,30,30
11: 30,31,30,30,31,31
12: 31,31,30,31,31,31
13: 31,32,31,31,32,31
14: 31,32,31,32,32,32
15: 32,32,31,32,32,32

Layer-cake sum of exact residue-bin capacities at depths r_(i,h) through 27 = 55029272553. For depths28..34 use the collaborator's exact separate prime-to-3 counts over the whole first dyadic band:
357914313,89479672,22368688,5591884,1398293,349069,86954.
Bound d35..46 by C34; total extra upper bill 478232321 (counting the first band just once, irrespective of thresholds). Middle band [2^87,2^96] free threshold32, unchanged conservative whole-band tail bill 2860702900. Upper band [2^96,2^118] free threshold42, price weight<=1/1024 (ignore W), exact C42,C43=5726617759,1431660638, unrestricted peer C44,...,C47=536877225,134235201,33568302,8392015; bound d48..59 by C47. Total upper bill 7972055320. Therefore
 J+20(X-1)g/8 < (673/16+20/1024)m + 66340263094.

## Lattice certificate
The same signed basis P=(18340740190704,11571718688839), N=(83130157078217,52449289519716) has determinant1 and positive gaps E,-F. For cost below 10^13, the inverse-coordinate bounds of the previous proof at theta=20 give 0<=a<=4, -1<=b<=1. Exact rational atanh intervals (260 terms at 10^100) certify the minimum lower cost floor as **7297278427511**, at (a,b)=(1,0). Hence
 (7297278427511-66340263094)*16384 > (673*1024+320)*171829589723.
Every m<=171829589723 is impossible under the stated hypotheses.

This is the first numerical incorporation here of the coolant as a literal residue-adjusted gap price across expanding as well as contracting macro legs, using both height and residue. The upper/middle bands and deeper low histograms are conservative rather than optimally binned. No unrestricted Collatz claim.
