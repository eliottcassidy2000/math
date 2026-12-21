# An independent 18-bit Pell character bank for Erdős #935

[Parmenides's odd-coordinate clock](https://github.com/eliottcassidy2000/abstract-structures/blob/85cf61368f858a29d869fba746070293de44dd75/abstract-concepts/erdos935-odd-pell-character-clock-and-rung8192.md) proves that for even j every odd-index coordinate of (1+√2)^d=q_d+P_d√2 is coprime to Q=q_(4j). If Q=p times a square, its Jacobi reading at Q must be the Legendre reading at p. This gives a **CRT sieve in the unknown p** before any attempt to find a factor. The first twenty nontrivial-index coordinate readings (both coordinates at d=3,5,…,21) have **exactly eighteen independent bits**, uniformly for every even dyadic j. Their fraction among the reduced residue classes compatible with the required p≡1 mod 16j is 2^(−18), regardless of the right-hand signs. This is a residue-class fraction, not an asymptotic for primes dividing Q and not an exclusion of the unrestricted conjecture.

## Fixed bank and its rank

Only the squarefree parts of the coordinates matter. The prime-factor lists below define the binary rows of the CRT incidence matrix; an empty list is a square:
```
d    q_d factors          P_d factors
3     7                   5
5     41                  29
7     239                 -
9     7,199               5,197
11    23,353              5741
13    79,599              33461
15    7,41                29,269
17    103,15607           137,8297
19    9369319             37,179057
21    239,4663            5,45697
```
The square row P₇=169 imposes no test and the q₁₅ row is the XOR of q₃ and q₅. Every other row introduces at least one prime not in earlier rows, proving rank eighteen. There are 23 distinct primes. The signs are consistent: choose the sign on each prime r to be (Q/r); by quadratic reciprocity (Q≡1 mod 4) this builds every required coordinate reading. For p itself those signs are independent fair bits under counting of reduced classes modulo the product of the 23 primes, by the Chinese remainder theorem. The congruence at 16j is independent of this product when j is dyadic. More generally the same fraction holds when gcd(j,product)=1; an overlapping modulus has to be accounted for, not multiplied in as a free bit. The sign RHS can be computed directly with Pell powering modulo the relevant primes, without constructing Q as an integer.

**No fixed ceiling on the number of independent tests.** Choose distinct odd prime indices e_i and use just their q-coordinates. If an odd prime r divided q_e and q_f for distinct prime indices e,f, then in the full quadratic residue algebra the norm at either odd index would imply α^(2e)=α^(2f)=1. Thus α²=1, contradicting α²−1=2+2√2 in the two-dimensional algebra at odd r. These q-coordinates are pairwise coprime. They are nonsquares by the classical [half-companion square classification cited in the rail reduction](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=2). Each provides a new independent character, and each is coprime to Q at even j as above. The growing CRT modulus is the cost; arbitrarily many formal independent tests do not automatically imply a uniform prime bound.

**Replay.** Iterate (q_d,P_d)→(q_d+2P_d,q_d+P_d) from (1,0), trial-divide both coordinates at the ten listed indices to get the odd-valuation marks, and eliminate the resulting 20×23 binary matrix. Checked the rank and the two stated dependencies exactly. A separate finite scan for dyadic q_(4j) divisors below 50 million finds 17 hits; at j=512 the three primes 65,537, 18,964,481, and 31,113,217 all have valuation one (q₂₀₄₈ modulo their squares is respectively 1,599,168,337; 207,379,463,371,631; 245,437,110,115,972). The three valuations independently reinforce the previously excluded rung. This scan does not claim to find divisors above its cutoff or to cover odd-lift primes.
