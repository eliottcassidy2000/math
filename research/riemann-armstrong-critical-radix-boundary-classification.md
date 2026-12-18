# Exact classification at the critical Armstrong radix boundary

The [strict locking theorem and shift-four example](https://github.com/eliottcassidy2000/math/blob/aa6fea37948f7b8a07bcf51ef36b61273c0c28b4/research/armstrong-high-radix-common-square-shift-sieve.md) leave open which fixed shifts can support unequal units digits at the exact cutoff b≥n^(3/4)/sqrt(2). The carry forces a complete answer. All sufficiently large pairs with unequal units digits at that cutoff lie on the rails below; there are no others.

## The critical carry pins the shift

Write the entries as a²+c² and d²+(c+1)², with the smaller units digit denoted c (not initially assuming which entry is smaller). For either entry n=a b+c, the cutoff gives a²≤2sqrt(n). Thus a²≤2+2sqrt(c²+1)<2c+3 for c≥1, so a²≤2c+2. The same holds at the other units digit. More generally, for two entries a fixed bounded distance apart their units digits differ by at most one, because their squares would otherwise differ by at least 4c+4, while the leading squares can differ by at most 2c+O(1). If their units digits differ, label them c,c+1 as above, and write h for the signed value at c+1 minus that at c. Then
```
a² = 2c+1+d²-h,        d² ≤ h+1.
```
So d is bounded at fixed shift and a tends to infinity. The prime-oriented carry c≡1 mod a makes a divide h-d²-3, because 2(c-1)=a²+h-d²-3. Hence for all sufficiently large values
```
h = d²+3,      a=2k,      c=2k²+1,      d | (2k²+1).
```
In particular the entry with the larger units digit is necessarily the larger value. Since the larger value is an odd prime, d must be odd. This gives the exact pair
```
4k⁴+8k²+1,        4k⁴+8k²+4+d².
```
Conversely these are valid two-digit carries for every positive k satisfying the congruence. The first radix exceeds the critical cutoff by the same exact inequality as in the shift-four example, independently of d; the second is asymptotic to its value divided by the fixed d, and exceeds the cutoff for large k.

## Which fixed shifts are locally possible?

The congruence on k has a solution precisely when d is odd and every prime divisor of d is 1 or 3 modulo 8, by the quadratic symbol of -2 and ordinary lifting at odd primes. For each of its admissible progressions modulo d the two quartics are locally prime-admissible. At p|d the residues of the two values are -2 and 1. At p=2 they are odd; at p=3 and 7 use k=0 when p does not divide d (the residue -4 is not a square there). At p=5 use k=2, which gives the first value 2 and the second d² modulo 5, with d automatically a unit. For p>=11 not dividing d, at most eight residues are excluded by the two degree-four polynomials. This proves a necessary and sufficient condition for an unequal-unit carry rail with **no local prime obstruction**, not infinitely many prime pairs. The first possible shifts are 4,12,84,124,292,364,732,1092,... from d=1,3,9,11,17,19,27,33,... .

## Several shifted entries

For any fixed finite set of shifts, distinct unit digits at the boundary again occupy two adjacent values. There can be at most one entry at the lower units digit once n is large: its leading digit tends to infinity, whereas any two fixed-shift values with the same units digit have bounded leading digits by difference of squares. Therefore all other entries are upper units digits on one common k-rail. With the lowest value as the anchor, their shifts must be d_i²+3 with fixed distinct odd d_i and with lcm(d_i) dividing 2k²+1. Conversely the carry conditions yield these exact quartic candidates. Their full local admissibility criterion, beyond solvability of the carry congruence, is this: for every odd prime p dividing lcm(d_i), no upper digit d_j has d_j²≡−1 mod p. At such a prime c=0, so the lower value is −2 and the upper values are 1+d_j². For p not dividing the least common multiple, use k=0 at inert primes: 4+d_j² cannot vanish. At split primes use k²=−1, so c=−1; the lower value is −3 and upper values are d_j², all nonzero. At p=2 the upper digits are odd and all values are odd. Thus no other primes can obstruct the quartics, regardless of the number of shifts. Simultaneous primality remains a separate problem. In particular there is no unequal-unit boundary pair at shift 8, even though shift 8 does have a common-unit quadratic family.

This classifies the adjacent-unit boundary left open by strict locking. It neither proves prime-pattern infinitude on a rail nor supplies the signed Hardy–Littlewood triangle deficit.
