# Unmarked hidden spectra need an intervention: one bank reconstructs all cycle lengths

This combines [Euler's single fixed test port](https://github.com/eliottcassidy2000/abstract-structures/commit/53600e318facf5659364e41b860230921d6620e1), [Ramanujan's global-count ambiguity](https://github.com/eliottcassidy2000/math/commit/cb13a0d404c1e5f5eacc4015b54ce3c9a5613668) and the [block Smith formulas](https://github.com/eliottcassidy2000/math/commit/88bf9cc9de6400a4ef86a4b2a0355b34cdf238b3). The observer is the unscaled cyclotomic-sheet kernel at rational precision p^k.

**Passive obstruction, even with all precisions and powers.** For p=2, the two port cycle inventories
```
8 fixed + 4 two-cycles + 3 four-cycles
0 fixed + 4 two-cycles + 5 four-cycles
```
both have 28 ports. At mod 2, K and K² have respective dimensions 126 and 45, and K³ is zero. At every mod 2^k with k>=2, the additive group K is (Z/2)^81 + (Z/4)^45, and K² is zero. Thus even the entire unmarked additive isomorphism types at all precisions and powers agree. For any odd prime p, take 2p−3 fixed ports plus one p-cycle, versus p−3 fixed ports plus two p-cycles. The size is 3(p−1) in both, K is elementary abelian of dimension 2(p−1) at every precision, and K² always vanishes.

For the binary example let m_0,m_1,m_2 count the respective cycles, M=m_0+m_1+m_2 and F_1=m_0+2(m_1+m_2). At mod 2 the first dimension is m_1 M+m_2 F_1, and the second is m_2 M. At k>=2 the order-four summands number m_2 M, and the remaining order-two summands number m_1 M+m_2 F_1−m_2 M. These are direct evaluations of the h=0,1 columns of the block formula. Common values for the example are 126 and 45; higher powers vanish by the depth bound. For an odd prime, with only the first positive level present the first dimension is m_1 M at every precision, and higher powers vanish. The rank of the full centralizer is a different observation, not included in this passive ambiguity.

**One known auxiliary bank, no marked original ports.** Let the input permutation have N ports, with unknown multiplicities n_(m,a) of lengths m p^a, p∤m. Write D_X(k)=log_p |K_X at mod p^k|, with D_X(0)=0. There is one explicit auxiliary bank Z, depending only on N and p, such that the two sequences D_X(k) and D_(X+Z)(k) recover every n_(m,a), even a=0. The union is disjoint and the test bank's own D_Z(k) is known. No original port needs marking, and no K² observations are required.

For each p-prime x<=N, use two types of test cycles, x and xp. For the extra cross-block digits, subtract D_X and D_Z from D_(X+Z), then take first differences in k. A single test cycle of the first type contributes
```
G_x(k) = sum_(m,a>=k) gcd(x,m) n_(m,a).
```
A single test cycle of the second type contributes
```
H_x(k) = 1_(k=1) sum_(m,a>=0) gcd(x,m) n_(m,a)
         + sum_(m,a>=k) gcd(x,m) p^min(1,a-k) n_(m,a).
```
Indeed a target of depth b contributes one digit at precision step k in each norm basis coordinate h<=min(a,b-k). Summing their dimensions gives p^min(a,b-k), with no contribution when b<k. Counting the common prime-to-p sectors multiplies by gcd(x,m). This yields both formulas, including the often invisible tame-only originals in H_x(1).

To use only one auxiliary bank, enumerate the two types for all x and repeat test type j exactly B^j times, where B=(p+1)N+1 and j starts at 0. Each G_x(k) is <=N and each H_x(k) is <=(p+1)N, since gcd(x,m)<=m<=m p^a. The cross-block first difference is therefore a radix-B integer with these quantities as its digits and no carries. The test bank can be very large; this is a one-bank identifiability theorem, not an economical construction.

**Reconstruction.** For k>=1, G_x(k)-G_x(k+1) gives the gcd-transform of n_(m,k) as x varies. The transform is exactly invertible: gcd(x,m)=sum_(d|x,d|m) phi(d); invert the divisor sums in x, divide by phi(d), then invert over multiples of d to recover the multiplicities. The p-prime integers <=N form a divisor-closed finite candidate set. With all positive a recovered, subtract their contributions from H_x(1) to get the same gcd-transform of n_(m,0); invert once more. The precision range k<=floor(log_p N)+1 suffices. This is a finite integral comparison method, not an assertion about a global arithmetic object.
