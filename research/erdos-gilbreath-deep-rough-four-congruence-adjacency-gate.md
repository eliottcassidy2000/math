# Four sharp congruence gates for deep rough adjacency

[Nemenyi's single-diagonal gate](https://github.com/eliottcassidy2000/math/blob/20b750b28e636e9ac78079f699d22c4c11a9582c/research/nemenyi-gilbreath-deep-rough-adjacency-two-residue-gate.md) shows that, for odd Q≥5, H²<Q, and a window I of length L≤Q in (Q²,Q²+2QH], every surviving composite after sieving through Q has one common factor midpoint A. The modulus-four gate can miss both a forced prime and the correct lower count. The following sharpening is purely about this deep local regime, not generic prime-gap hardness or a Gilbreath proof.

## Replace modulus four by twelve, twenty-four, thirty-six or seventy-two

Write each surviving composite as N=A²−b², where b≥0 and b has parity opposite to A. The two prime factors exceed Q, so neither is divisible by 3. In particular
```
3 | A  =>  3 ∤ b;       3 ∤ A  =>  3 | b.
```
This gives the following four necessary congruences:
```
A odd,  3 | A:  N ≡ A²−4 mod 12.
A even, 3 | A:  N ≡ A²−1 mod 24.
A odd,  3 ∤ A:  N ≡ A²   mod 36.
A even, 3 ∤ A:  N ≡ A²−9 mod 72.
```
For the last row use b=3k with k odd, so b²≡9 mod72. For the second row use b²≡1 mod8 and modulo 3. The first and third rows follow by b being even. Even without knowing A, all possible composites occupy **one** class mod12. Thus two survivors in different classes mod12 force a prime, even when they have the **same** class mod4.

A midpoint can also be excluded by interval arithmetic without individually testing primality: it must have Q+2≤A, 0≤b≤A−(Q+2), and b² in [A²−sup I,A²−inf I]. Retain only midpoints consistent with these tests. For a retained A let R(A) count rough survivors in its displayed class and let C(A) count the permitted b in that interval obeying parity and the ternary test. If R is the rough population, the number of genuine primes is at least
```
R − max_A min(R(A), C(A)),
```
with maximum zero if there are no eligible midpoints. This follows by injectivity of b↦A²−b² for b≥0 and by the one-midpoint hypothesis. As an easy sight-only bound, put M=1+floor(sqrt(L)/2). If 3∤A then C(A)≤1+floor(sqrt(L)/6) since b has step six. If 3|A then C(A)≤ceil(2M/3) since each three consecutive positions of the appropriate parity lose exactly one.

## Replay and sharpness

At Q=27 and H=5, between the primes 839 and 859 the rough survivors are **841, 853, 857**, all 1 mod4. The old bound allows all three to be composite. The only possible midpoint is A=29: with factors ≥29 the next midpoint is at least 30 and its first possible product is 29·31=899. Therefore the only possible composite class is 29² mod36, with radius step six. This proves at least two intervening primes, without testing them separately. Independent trial division finds 841=29² while 853 and 857 are prime.

None of the four uniform moduli can be enlarged to a proper multiple on its midpoint case. The following pairs are actual rough semiprimes in the stated band, and their differences equal their row moduli:
```
A    Q   H   b values   products        difference
105  99   7   2,4        11021,11009     12
102  95   8   1,5        10403,10379     24
103  95   9   0,6        10609,10573     36
260 249  12   3,9        67591,67519     72
```
The first row uses the historical `{101,103,107,109}` packet without assigning any supernatural role to those labels: the two symmetric prime pairs occupy the exact sharp residue gap of the same multiplication diagonal.

This marked near-square obstruction complements the [one-prime anchor construction](https://github.com/eliottcassidy2000/math/blob/4c1095f3eb40543676418f0f56b98db490d8146a/research/erdos-gilbreath-one-actual-interior-prime-every-ferrers-chamber.md). The latter is uniform in growing chambers at shallow roughness. The present theorem uses absolute height and coupling, but needs a much deeper sieve. Neither transfers to a uniform next-prime estimate at the prime-2 Gilbreath wall.
