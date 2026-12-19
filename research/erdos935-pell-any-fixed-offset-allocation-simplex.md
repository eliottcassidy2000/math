# Erdős 935 Pell construction: arbitrary fixed allocation among named offsets

**Proved unconditional lower construction.** Use the marked Pell sequence α=3+√8, α^j=x_j+y_j√8 and n=x_j²−1. Let I be any nonempty finite subset of the offsets
```
{2} ∪ {x_s² : s≥1 odd}.
```
For any positive allocation weights λ_c, c∈I, summing to 2, there are unbounded common starts for which
```
B₂(n+c) ≥ (log n)^(λ_c−o(1))    simultaneously for c∈I.
```
The indices, offsets, and weights are fixed as n grows. An interior allocation with sum less than 2 follows by increasing the weights first. This extends the [balanced two-offset bank](https://github.com/eliottcassidy2000/math/blob/73c75c31fe92c6462eeae6466725ea34e9b00d97/research/erdos-935-pell-two-offsets-balanced-square-banks.md). It is a lower construction, not an upper bound on the true allocation region or a theorem about typical starts. Compare the [distributional allocation simplex](https://github.com/eliottcassidy2000/math/blob/95d78ed07545816fe77c5f48485f82dc4c93f1a9/research/erdos-powerful-block-tail-allocation-and-prime-tilt.md): the mechanism here is disjoint period support, not statistical conditioning.

## Separate the entire period supports, for any fixed number of colors

Write K=|I|. Use the prime progression 13 mod 120 for offset 2 and the progression 43 mod 120 for all chosen odd-square Pell offsets. In the first progression h_p=(p+1)/2 and in the second h_p=(p+1)/4. Use primes y/2<p≤y. Choose an integer A>4 log₂ K+4, let z=(log y)^(2A+6), w=y/(log y)^(A+4), and retain only candidates for which h_p has no prime ≤z or >w and 2^ω(h_p)≤(log y)^4. The same three estimates as in the cited two-offset proof give ≫_K y/(log y log log y) candidates in each progression:
- On the fixed prime progression apply the dimension-one fundamental lemma to p+1, excluding relative density 1/(ell−1) for ell>5, with level y^(1/3) below Bombieri–Vinogradov. The change from power 20 to any fixed power in z leaves the main order unchanged.
- A factor ell>w would give p+1=a ell with a≪(log y)^(A+4). The [uniform two-form sieve](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) and ∑_{a≤U}1/φ(a)≪log(2U) bound those losses by O_K(y log log y/(log y)²). That is negligible against the first count.
- The divisor sum ∑_{h≤y+1}2^ω(h)≪y log y bounds losses for the third test by O(y/(log y)^3).

Independently color every prime in (z,y] with one of K named colors. A candidate belongs to color c only if all prime factors of p h_p have that color and p is in c's specified progression. Each survives with probability at least 1/(K(log y)^(4 log₂ K)). For a fixed color the variance of its count is O(y+y²/z+y log y): two tests are independent unless their supports meet, and a prime ell can be in O(y/ell+1) candidate supports. The variance is little-oh of the squared expectation. Using the union bound with fixed K, there is a coloring with enough survivors in every color to select m_c=⌊(λ_c/2)y/(log y)^A⌋. This also handles many colors with the very same residue progression: the colors enforce that a prime, and every period factor, belong to at most one bank.

Write R_c for the product of the selected primes and L_c for the lcm of their p h_p. The L_c are pairwise coprime and odd. The combined auxiliary logarithmic cost per bank is O(w+√y log y) by Chebyshev and the higher-power count, while log R_c∼m_c log y. Thus log L_c∼log R_c∼m_c log y.

## One CRT start for every offset

Take j even. For offset 2 enforce 2j+1≡0 mod L_2. At c=x_s² enforce j+s≡0 mod L_c. The conditions are compatible since the L_c are odd and coprime. For the c=x_s² conditions, both s and j+s are odd, so (j+s)/L_c is odd; for offset 2 the corresponding quotient (2j+1)/L_2 is also odd. Choose j comparable to the full CRT modulus 2∏L_c.

For a prime in the first class, α^(p h_p)≡−1 mod p² and hence α^(2j+1)≡−1 mod p². This marks n+2. In the second class α^(2p h_p)≡−1 mod p² gives α^(2(j+s))≡−1 mod p²; it follows that x_(j+s) is 0 mod p². The exact identity
```
n+x_s² = x_(j+s) x_(j−s)
```
places that square at its named offset. Therefore B₂(n+c)≥R_c² in every bank. Since log log n=log j+O(1) and ∑ log L_c∼(y/(log y)^A)log y, the log-log share of R_c² tends to precisely λ_c. The archimedean conversion and the signed phase mark are the same as in the two-bank result.

### Finite four-bank control

For offsets 2,9,9801,11309769, take primes 1093,1123,1483,1723, with periods 597871,315563,550193,742613, respectively. Their periods are pairwise coprime. The common even representative j=126729214142932530578292 gives n+c≡0 mod p² at all four named offsets, by direct modular powering of 3+√8. This verifies the phase calculation in a nontrivial many-offset board, independently of the asymptotic sieve.
