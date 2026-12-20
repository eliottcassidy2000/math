# The admissible triangular-ramp caps have a sparse local obstruction

For the [two ramps surrounding H,H−1,H](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md), the all-prime-admissible cap density at family depth n=2^(s+1)−1, n≥15, is
```
(432/5005) · ∏_(17≤p≤n−2, p≡3 mod 4)(1−1/p) · [1+O(1/n)].
```
The only large saturated prime obstruction is p≡3 mod 4 and 12H≡5 mod p. Full-wheel multiples are sufficient, not necessary. Cap admissibility is not actual prime realization.

Use left offsets −j(j+1), j≤L, and right offsets 6H−2+j(j+1), j≤R. The two unpaired offsets are 2H and 4H−2. Each signed quadratic image fills its full field image as soon as its ramp length is at least (p−1)/2: inputs j from 0 through (p−1)/2 are distinct up to the sole fixed point of j↔−j−1. In the dyadic-minus-one family both sides saturate every p≤n−2. A residue y outside the saturated quadratic images corresponds to two nonzero nonsquares A=1−4y and B=9−24H+4y, with A+B=C=10−24H. If C≠0 the exact number is [p−2+2χ(C)−χ(−1)]/4, by expanding indicators and completing the square. For p≥17 it is greater than two; the two inner offsets cannot kill all. If C=0, there are (p−1)/2 choices when p≡1 mod 4, and none when p≡3 mod 4. This gives the criterion. At nonsaturated p≥17 failure still requires that criterion, since full saturation only adds forbidden positions.

The complete forbidden cap lists at small saturated primes are
```
p=3: 1
p=5: 1,2,3
p=7: 1,2,3,5
p=11: 2,5
p=13: 9
```
Their allowed fractions multiply to 432/5005. To replay the table, at each p iterate H=0,…,p−1, insert 2H and 4H−2 into a set of residues, then insert −j(j+1) and 6H−2+j(j+1) for 0≤j≤(p−1)/2. The forbidden caps are exactly those producing set size p. CRT multiplies the prime-by-prime fractions. Prime 2 imposes no test; primes >n+2 cannot be filled by cardinality. The unsaturated interval (n−2,n+2] contains at most two odd primes, each taking out at most one class, which gives the stated relative error. Restricting caps to H>2L does not change density.

The argument keeps the signed quadratic sides as one marked comparison, related to [triangular coordinates](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md), [compatible square-class signs](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33), and [coherence versus local cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923). The sum C, not either marginal class distribution, controls the rare obstruction.
