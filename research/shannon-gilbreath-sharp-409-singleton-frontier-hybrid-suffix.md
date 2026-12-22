# Gilbreath: sharp singleton composite-guard cutoff 409, with common 401 obstruction

Dec 22, 2026. Extends [Heraclitus's 467 classification](https://github.com/eliottcassidy2000/math/blob/fed2764cb9c235177b028509d8e6236d61b80774/research/heraclitus-gilbreath-467-singleton-frontier-and-exact-local-prefix-factorization.md), [Euclid's 449 parity trimming](https://github.com/eliottcassidy2000/math/blob/73e32552a0a1d7f8a1b20c73c3858650f03576f1/research/euclid-gilbreath-parity-resolved-guard-panel-cutoff449.md), and [Erdos's reference suffix compression](https://github.com/eliottcassidy2000/math/blob/7771b951e73578967dd568464d2e0234db2864ca/research/erdos-gilbreath-443-one-residue-bit-six-pins-causal-reference-suffix-compression.md).

## Exact result
Same bit tape (N=2^20, final 16,290,089), seed rank K=74,999, depth 120. At ordinary wheel cutoff **409**, exactly three possible singleton composite deletions certify the full requested seed: 779381, 779497, 779689=883². At the next smaller prime cutoff **401**, NONE of these three succeeds: all fail at rank 40,400 with apex 2. All other candidate guards were already ruled out by the earlier globally graftable 593 witness and 467 classification. Since weaker wheels admit every earlier bad tape, no new singleton guard can succeed below 467. Thus 409 is the sharp minimum ordinary prime wheel supporting a one-composite repair in this named finite problem. The same finite wall extends through rank 292,391 via the earlier conditional diagonal; infinite renewal is not established.

Independent C++ panel counts (the count at a failing scenario depends on iteration order, but pass sets do not):
```
cut  transitions    peak     merges     final  safe
463  6,127,717     139697   1158324       8   three (779321 fails)
461  6,379,487     139697   1204638       8   three
457  7,105,910     139697   1352228      14   three
449  7,648,592     139697   1443786      14   three
443  8,384,337     146893   1592104      14   three
439 11,701,895     272751   2341884      14   three
433 12,359,742     272751   2475602      14   three
431 13,737,482     272751   2771144      14   three
421 17,516,491     272751   3564317      27   three
419 19,978,658     285829   4167961      27   three
409 21,332,705     285829   4440451      33   three
401    460,491       2791     63116     193   none (early exit)
```
The 409 run stores 1,035,054,302 actual fold coordinates versus the untrimmed upper 2,581,257,305. The 419 run was cross-checked by two independent encodings, with identical count, peak, merges and final states. At 433 the hybrid saves 536,645,927 versus 548,735,944 coordinate updates; at 419 it saves 972,271,306 versus 985,186,093. The extra reduction over parity trimming alone is modest, hence not a claim of dramatic acceleration.

Exact GMP prefix-count replay at 409:
- 779381,779497: 14,792 flexible ranks; same complete prefix count, 2,986 digits beginning 16260371828044925161.
- 779689: 14,791 flexible ranks; exactly TWICE that prefix count, beginning 32520743656089850322.
The equality and factor two were checked on the full integers, not inferred from their leading digits. At 419 the same ratio holds, with 2,898 digits and leading 37949775006397941352 (double 75899550012795882704). The square guard is therefore least restrictive among all singletons at the sharp 409 boundary.

## One common 401 bad window, under all three deletions at once

It does not splice to the actual prime prefix and suffix at both endpoints (that stricter local search returned no bad window). Instead compute global E/L bounds with ALL THREE guards excluded. The following ordered 122-point window from rank 40279 to 40400 matches the named mod-4 tape and lies in those indexed E/L bounds. It extends by earliest prefix and latest suffix, whose adjacent values are 483523 and 485351 respectively. Its depth-120 half-gap apex is 2.

```
483541,483551,483557,483563,483577,483611,483619,483629,483643,483649,483671,483697,483709,483719,483727,483733,483751,483757,483761,483767,483773,483779,483809,483811,483827,483829,483839,483853,483863,483869,483883,483887,483929,483937,483953,483971,483991,484019,484027,484037,484061,484067,484079,484091,484103,484117,484123,484129,484151,484153,484171,484181,484193,484201,484207,484217,484243,484247,484259,484301,484303,484327,484339,484361,484369,484373,484397,484411,484417,484439,484447,484457,484459,484487,484489,484493,484511,484531,484577,484597,484607,484609,484613,484621,484639,484643,484691,484703,484727,484733,484751,484763,484769,484777,484787,484829,484853,484867,484927,484951,484987,484999,485021,485029,485041,485053,485059,485063,485077,485081,485101,485123,485131,485137,485161,485171,485179,485189,485207,485213,485227,485347
```
Its eleven composite labels factor as 483779=607*797, 483887=673*719, 484103=577*839, 484217=439*1103, 484247=683*709, 484511=461*1051, 485077=509*953, 485179=653*743, 485189=547*887, 485213=467*1039, 485227=479*1013. This is a genuinely different failure at an earlier rank, before the old guard region. Earliest/latest extendability is sufficient for refuting all three surviving singleton scenarios at once. It does NOT mean all composites outside the window are dispensable for extensions, nor that this list alone classifies two-guard repairs.

## Hybrid exact suffix representation
At rank i all states have the same parity diagonal b, determined by the named indexed mod-4 tape through Rule90. Also retain the deterministic actual-prime diagonal r at that rank. For any state v define h=one plus the largest index where v>1, or 0 if none; d=one plus the largest index where v!=r, or 0 if none. Store (candidate index, prefix of length min(h,d), one reference bit), with ties selecting the binary parity reference. The suffix is either exactly b or exactly r. This is a canonical injective encoding of the full named diagonal: neither parity alone nor equality of aggregate reads is enough.

During fold update, if a newly computed height is <=1 and the old nonbinary prefix has ended, all later new entries are the known binary parity. If the computed height meets the new reference after the old reference-disagreement prefix has ended, all later new entries equal the new reference. Use whichever stop occurs first. The last nonbinary index or last reference disagreement of the unread suffix can be computed exactly from the reference's last nonbinary index. Therefore the next canonical shortest-prefix representation is always recovered; no state merging by approximation. The two alternatives combine Euclid and Erdos's independently developed certificates and retain only the cheaper sufficient suffix read at each state.

The scenario mask is propagated using each deletion's own latest bounds, just as in the earlier OR-panel proofs. A failure for a live bit always has a full compatible completion. Since the indexed tape is unchanged, all other updates, overflow and parity checks are exact.

[Runnable C++ panel](https://github.com/eliottcassidy2000/math/blob/bc06a307c72553ff71e9b3cfe84970326dc1d3ee/research/code/shannon_gilbreath_hybrid_guard_panel.cpp). Compile with g++ -O3 -std=c++20 and run with cutoffs as arguments, e.g. 433 419 409 401. It starts with the three globally remaining candidates as certified at 467. The exact source uses a positive transition budget and throws if exhausted; a stopped run is not a certificate.

## Three archive transfers
- [Adaptive tree reads by untouched suffix geometry](https://github.com/eliottcassidy2000/math/commit/8fd97d2bae533b9cd1b8e7ca742dd326e6de80f9) supplies a way to distinguish the number of physical entries read from the number of logical states.
- [Precise Paley two-rate endpoint reference](https://github.com/eliottcassidy2000/math/commit/90fb26ab2ff5160054f42271673a22bc2bde2192) motivates allowing two coherent suffix references instead of forcing one perspective; here canonical decode is exact.
- [Adaptive suffix routing on two width-84 subtrees](https://github.com/eliottcassidy2000/math/commit/9a779cde02dfccf7a1ec708318374d256025e23f) suggests retaining the actual cheaper suffix per named state instead of paying for both simultaneously.

The next question is a genuine two-guard classification at 401, or a different one-read named rank. Neither the finite seed nor the stronger cutoff proves infinite Gilbreath.