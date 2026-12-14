# A height-five source admits an arbitrarily delayed last toll in the full wheel

Combines the [forced gcd toll times](https://github.com/eliottcassidy2000/math/commit/1fa790f1cf27346364f8b7eb8986648dcce4313d), [Weil's square-tail wheel model](https://github.com/eliottcassidy2000/math/commit/c7f94757721ca6c9eab182649994db79dc93187d), and [Shannon's anchored mixed-modulus separator](https://github.com/eliottcassidy2000/math/commit/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e).

Take the normalized gap tape (5,1,2,3,4,...) and truncate to d+1 gaps, d≥3. Increase just the last gap by 1, so it ends (...,d−1,d+1). The first difference row is (4,1,...,1,2) and the second row is (3,0,...,0,1). There are two separated endpoint pulses. Until they are adjacent, each persists and the intervening zeros just shorten by one. The final difference is |3−1|=2. Its larger-parent route from 5 pays exactly 1 at steps 0, 1 and d−1, and pays zero between them. Keeping the last gap unmodified instead makes the 3 persist.

Prime offsets are 0, 10 and Q(j)=12+j(j+3) for 0≤j≤d−1, except that the final Q(d−1) is increased by 2. This finite pattern is admissible for every d not congruent to 1 mod 3. For an odd prime q≥7, the complete quadratic image has (q+1)/2 residues; the two initial offsets and the modified endpoint add at most three. For q≥11 this does not exhaust the field, and at q=7 the unmodified complete set is {0,1,2,3,5}, so adding one is safe. At q=5 the unmodified complete set is {0,1,2}, again safe. At 2 all offsets are even. At 3, Q(j) is j²; the modified endpoint remains in {0,1} when d−1 is not zero modulo 3. Conversely if d≡1 mod 3 and d≥4, the unmodified offsets already include both 0 and 1, and the final offset contributes 2, so it is inadmissible. The unmodified infinite tape is admissible at every prime by the same proof.

Actual consecutive prime examples (checked by a full sieve through 20,000,000):
```
d=3: 2647, 2657, 2659, 2663, 2671
d=5: 1751557, 1751567, 1751569, 1751573, 1751579, 1751587, 1751599
d=6: 10125277, 10125287, 10125289, 10125293, 10125299, 10125307, 10125317, 10125331
```

The admissibility and tape result are unconditional and unbounded. Actual copies at arbitrary depth with all intervening entries composite would follow from the prime tuple conjecture with a fixed finite CRT guard list at each chosen depth; the displayed examples are finite. This does not furnish an orange cell on the prime-3 wall. It rules out proving tier five using only the three local tolls and all-prime local admissibility, without using their placement relative to the actual anchor. The remaining direction is a jointly indexed separator: a latest odd wall height s and a row-two nonmultiple of 3 in the compulsory overlap from d−s to s−2, as in Shannon's criterion.
