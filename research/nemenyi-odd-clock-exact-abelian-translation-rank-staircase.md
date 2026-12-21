# The abelian translation-rank staircase for every odd clock

Use [Littlewood's common-mark odd-cycle system](https://github.com/eliottcassidy2000/abstract-structures/blob/2821c5bb22845f080edc70300db3cd4e0c6ab581/abstract-concepts/automorphism-tower-halting/cyclotomic-common-mark-companion-presentation.md) with odd ℓ≥3. It has phase C_(2ℓ) and joint translation module given by the companion polynomial (X+1)(1+X+⋯+X^(ℓ−1)). From the true marked words of length at most L, form the largest **abelian translation envelope** with that separate fixed phase: start with the free cyclic-shift module Z[X]/(X^(2ℓ)−1) and impose precisely the count vectors of those true words. The exact sequence of envelope ranks is
```
2ℓ      for L < 2ℓ+4,
ℓ+1     for 2ℓ+4 ≤ L < 4ℓ,
ℓ       for L ≥ 4ℓ.
```
The middle module is exactly Z[X]/((X+1)(X^ℓ−1)). This does not classify nonabelian translation models at those short depths or determine the minimum finite group order. It extends the [triangular integral rank staircase](nemenyi-triangular-clock-shortest-marked-presentation-depth-twelve.md).

## Count vectors and first access

Write c_j for the signed a-count at b-height j modulo 2ℓ. A true identity must have phase zero. Its translation kernel requires all pair sums c_j+c_(j+ℓ) to have a common value k, and ∑_(j=0)^(ℓ−1) (−1)^j(c_j−c_(j+ℓ))=0. The first condition is the reduced-cycle lattice, valid even for composite ℓ; the second is the dihedral rail. Because ℓ is odd, k must be even. Thus any nonzero k takes at least 2ℓ a-letters. With k=0 a nonzero vector needs at least four a-letters: the antipodal counts are opposite, and at least two distinct pairs must be used to obtain alternating sum zero.

Any true word with fewer than 2ℓ b-letters has a closed b-walk of width ≤ℓ−1. Its signed counts on at most ℓ consecutive heights vanish because the ℓ companion columns are an integral basis. Therefore no nonzero translation relation can appear before 2ℓ+4, and no relation with k≠0 can appear before 4ℓ. At 2ℓ+4 one full winding with four marks realizes the count polynomial (X+1)(X^ℓ−1). Its cyclic shifts generate the entire k=0 kernel: its elements have form (X^ℓ−1)Q with deg Q<ℓ, and the alternating condition is exactly Q(−1)=0. Consequently the quotient at this threshold is the displayed monic-polynomial module, of rank ℓ+1 and without torsion. At length 4ℓ the word (ab)^(2ℓ) has k=2. It generates the remaining cyclic quotient of relation modules, since k/2 attains one. All later relations hold already in that last module, whose companion degree is ℓ.

The early rank drop thus detects opposite-height cancellation in the full winding; the later one detects the common count all the way around the clock. They are distinct concrete instances of the gap between an individually marked receipt and consistency of the combined carrier.
