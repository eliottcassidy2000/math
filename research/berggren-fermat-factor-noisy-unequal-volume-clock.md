# Exact error distance for unequal-precision Fermat volume clocks

The [two-volume sharp lag law](https://github.com/eliottcassidy2000/math/blob/ecd8042ca366b5a9f74c5bf643460479251a7602/research/berggren-fermat-factor-two-volume-all-lags.md) assumed one exact volume. Here neither volume need be exact, and there may be any finite number of reports at different precisions. The answer measures corruption of whole reports, not individual base-p digits.

Take p≥5 dividing F_m with e=v_p(F_m), c=v_p(5), and stay in the stable Smith regime. Report i reads the normalized volume W at offset l_i modulo p^(K_i), with K_i≥1. The target is the starting phase modulo 2^(m+1). Write
```
d(i,j) = e+c+1+v_p(2^abs(l_i-l_j)-1),
d(i,i) = infinity (also for repeated offsets).
```
Two reports alone distinguish the two phases with the same leading volume digit **if and only if** min(K_i,K_j)≥d(i,j). More generally define
```
A_j = #{ i : K_i <= K_j and K_i < d(i,j) }.
```
For N reports the exact minimum Hamming distance between reports from *different starting phases* is **N − max_j A_j**. It follows that b wrong reports and s erasures are always correctable exactly when 2b+s is smaller than this distance. A single phase in a restricted model with fewer allowed phases is not being counted; this is the complete named Fermat clock.

## Proof: use the deepest agreement, not the earliest read

For any two different phases with different leading volume digits, every report differs, since the leading digit after a fixed lag is the same nonzero multiple of the starting digit. For the paired phases with the same leading digit, suppose a set of report positions agree between two candidates. Choose a deepest agreeing position j. Both candidates then have the same W_j modulo p^(K_j). Moving by a signed lag l_i−l_j, the normalized difference W_i−2^(2(l_i−l_j))W_j has its first branch-dependent digit in position d(i,j), with opposite nonzero leading values on the two branches. This is the two-volume lag formula. It continues to negative lag by applying the positive-lag formula at the earlier point and multiplying by the unit −2^(−2|l_i−l_j|); the earlier phase sign is the later sign multiplied by the same known nonzero 2^lag on both branches. Thus any agreeing i has K_i<d(i,j), and the size of the agreement set is at most A_j.

For the converse, start in the p-adic phase closures at position j and take two exact equal W_j on its two phase balls. Those balls have the same full image by the [one-volume Hensel calculation](https://github.com/eliottcassidy2000/math/blob/2652b3e99f40300a4a754eddd3b64e485cccf839/research/berggren-fermat-factor-volume-dyadic-clock-and-next-digit.md). Every read counted by A_j agrees. Each candidate is approximated by actual Fermat rungs in its phase to any finite collection of read precisions, so the same agreements occur for actual rungs; this does not assert exact equal infinite W at two different integer indices. Maximizing over j proves the distance. Disjoint balls in the space of whole-report words give the stated error-and-erasure criterion; for necessity, erase disagreeing coordinates first and distribute any remaining disagreements between the two candidates.

## Equal precision: only the largest lag class matters

If K≤e+c, all reads can agree and the minimum distance is zero. Otherwise put
```
M = 2^(m+1) p^max(0,K-2e-c).
```
By LTE, a pair fails the precision test exactly when its offsets agree mod M. Thus the distance is N minus the largest multiplicity of any offset class mod M. This also gives an exact design prescription when offsets may repeat or reside in a restricted window. With four distinct accessible classes, four reports correct one error, and three can never do so. More generally to correct b errors and s erasures, at least 2b+s+2 reports are necessary, and that many distinct accessible classes suffice.

At 641, e=1 and m=5. At mod 641² the four consecutive volumes at offsets 0,1,2,3 correct one wrong report and recover the full 64-phase clock. Four equally deep volumes at offsets 0,64,128,192 have distance zero. Raising those latter four reports by **one digit** gives distance three (the modulus for the lag classes is now 64·641). Neither claim uses F_5 being prime.

This is a same-prime, multiple-precision version of the [heterogeneous branch-clock distance](https://github.com/eliottcassidy2000/math/blob/6ed8d73f2b8050c419f275e119383012fced0cd4/research/berggren-fermat-branch-noisy-clock-distance_20261215.md) and the [Petersen sheet-bit distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/face-xor-and-petersen-pentagon-books.md). It recovers the missing local phase, not a global orientation lift or a bound on Fermat primes.
