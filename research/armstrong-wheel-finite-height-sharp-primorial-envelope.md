# The finite-height Armstrong wheel extrema agree with the primorial envelope

Write R(h) for the ratio of the two local candidate products for the marked triples {n,n+2,n+h} and {n,n−2,n+h}, on the primitive two-digit chart, for h a positive multiple of 6. This is not a ratio of prime counts. The [fixed-shift CRT construction](https://github.com/eliottcassidy2000/math/blob/dfd6b019a1d1faf88617d4fb7b1d3e735888ee02/research/armstrong-third-shift-crt-orientation-reversal.md) makes both signs of log R arbitrarily large. The [independent-wheel tail](https://github.com/eliottcassidy2000/abstract-structures/blob/e2aa30bc8a16ea05efc67ef529240ce97aa05833/abstract-concepts/armstrong-orientation-euler-law-sharp-deviation-tail.md) gives the limiting rarity. Here we locate the deterministic finite-height extremum to additive O(1/log H) in the log ratio.

Let c=log(4/5), let g_p be the local log ratio for p≥5, and for s∈{+1,−1} set
```
f_p(j)=s g_p(j),  m_p=max_j f_p(j),  B_s(y)=s c+sum_{5≤p≤y} m_p.
θ_5(y)=sum_{5≤p≤y} log p.
```
Let Y be the largest prime with θ_5(Y)≤log H. For either sign, as H grows,
```
max_{0<h≤H, 6|h} s log R(h) = B_s(Y)+O(1/Y),     Y∼log H.
```
Thus one can optimize the two orientations at finite height without making a probabilistic independence assumption on residues modulo a primorial larger than H. The prime cutoff is chosen by the product, not by substituting log H inside the error term.

## Upper bound: charge just the favorable divisor

The [local collision formula](https://github.com/eliottcassidy2000/math/blob/568b9cb65602d88d74a83d6aa2a77902ab63487c/research/armstrong-fixed-shift-wheel-random-euler-law.md) gives an absolute O(p^−2) remainder in f_p(j)=1/p+O(p^−2) at j=2s, −1/p+O(p^−2) at j=−2s, and f_p(j)=O(p^−2) elsewhere. In particular m_p=f_p(2s) for all sufficiently large primes. At smaller primes use the exact maxima. The favorable primes at an actual shift satisfy
```
sum_{p≥5, h≡2s (mod p)} log p ≤ log(H+2),
```
because they divide the single nonzero integer h−2s.

Price each favored collision at λ log p, with λ=1/(Y log Y). At a sufficiently large p≤Y/2, the maximum after subtracting this price is m_p−λ log p: the favorable gap is at least 3/(4p) and the price at most 1/(2p). At finitely many smaller p, use m_p, paying back only O(λ) total. For Y/2<p≤Y the priced maximum is at most m_p−λ log p+O(p^−2), since 1/p−λ log p≥0. For p>Y it is at most O(p^−2), since 1/p−λ log p≤0. Therefore summing and then paying for the actual favorable primes gives
```
s log R(h) ≤ B_s(Y)+λ[log(H+2)−θ_5(Y)]+O(1/Y).
```
The next prime is asymptotic to Y, by the prime number theorem. Its log bounds the slack log H−θ_5(Y), giving the upper estimate. In particular, it would be unnecessarily weak to budget both divisors h−2 and h+2 simultaneously.

## Lower bound: leave enough of the progression to average the unpaid primes

Let Z be the largest prime with θ_5(Z)≤log H−6 log log H−log 6. The prime number theorem gives Z∼Y and θ_5(Y)−θ_5(Z)=O(log Y), using the next-prime slack at Z as well. There are O(1) omitted primes between these two cutoffs, each with m_p=O(1/Y). Hence B_s(Z)=B_s(Y)+O(1/Y).

Pick any exact maximizing residue at each prime p≤Z, p≥5, and require h≡0 (mod 6). The CRT gives one progression modulo Q=6 exp θ_5(Z), with L≥(log H)^6−1 of its positive terms up to H. For a uniform term of that progression, any p>Z has a unit step modulo p. Up to Y² the mean absolute tail is bounded by
```
O(sum_{p>Z} 1/p² + (1/L) sum_{Z<p≤Y²} 1/p)=O(1/Y),
```
using the probability ≤1/p+1/L at each of the two collision residues. For p>Y², noncollision contributions cost O(1/Y²). The collision primes divide (h−2)(h+2), so there are at most log((H+2)²)/log(Y²) such primes, each of cost O(1/Y²). This is uniformly O(1/Y). Taking a progression term with tail no larger in absolute value than its mean proves the lower bound.

The structural point is distinct from the independent-wheel large deviation: the upper bound is a deterministic divisor budget; the lower bound uses one actual residue class with a small remaining sample, not a typical random chart. Neither statement evaluates the signed Hardy–Littlewood triangle deficit on primes.
