# Exact four-block tournament optimizer: Jacobsthal wheel and three primitive exceptions
Session 064. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000064-key-agreement-from-planted-clique/README.md) only; independent pure mathematics. Continues [dense three-block optimizer](https://github.com/eliottcassidy2000/math/commit/b49f74105d1e193f3d8ab005373a9b4fc2a92206).

For four positive odd half-blocks summing to even m, the self-converse Burnside edge-orbit count is m+4epsilon+2G where G is the sum of the six pairwise gcds. First impose global gcd1 (primitive sector).

**Theorem.** For every even m≥4 except 8,12,20, the unique maximizing primitive unordered profile is
(a,a,a,b), where b is the least positive odd value with (m−b)/3=a a positive odd integer and gcd(a,b)=1. Its G is 3a+3 (also 6 at m=4).
The three exact exceptions are:
- m=8: (1,1,3,3), G=8.
- m=12: (1,1,5,5), G=10.
- m=20: (1,1,9,9) and (3,3,7,7), G=14, exactly two maximizing profiles.
For arbitrary global gcd, enumerate odd divisors g of m, apply the primitive formula to m/g≥4, and multiply both maximizing profile and G by g. Taking the best of these values is an exact full four-block solution.

## 1. Uniform structural gap for profiles without a repeated triple
For unequal odd positive numbers x,y, gcd(x,y)≤(x+y)/4 because the reduced distinct odd quotients sum to at least4. No equal pair implies G≤3m/4. Two equal pairs (a,a,b,b) give G=m/2+4 under primitive gcd1. With exactly one equal pair (a,a,b,c) put B=b+c; then simultaneously
G≤a+(a+b)/2+(a+c)/2+(b+c)/4=m−B/4,
G≤a+2b+2c+(b+c)/4=m/2+7B/4.
Their minimum is at most 15m/16 (intersection B=m/4). Thus every profile without a repeated triple has G≤15m/16 when m≥10. This is a purely combinatorial capacity penalty and does not require factoring all profiles.

For a primitive repeated triple the gcd sum is G=3a+3=m−b+3. So it is optimal among triples to choose the smallest admissible b. If b<m/16+3, it strictly beats every nontriple.

## 2. An elementary growing-wheel bound, sufficient beyond m=320
If m≡4 mod6, take b=1. If m≡0 mod6, take b=3 unless m/3−1 is divisible by3, in which case b=9 works (m/3≡1 mod3). These choices for m>320 beat the structural bound.

If m≡2 mod6, take b≡5 mod6 coprime to m; since 3∤m, this is exactly gcd((m−b)/3,b)=1. Let k be the number of distinct odd prime factors of m (all ≥5). If k≤3, one of 5,11,17,23 is coprime to m, so b≤23 and for m>320 this strictly beats 15m/16.
If k≥4, look at b=6t+5, t=0,...,T−1. Each prime factor removes exactly one residue class of t, and inclusion-exclusion gives at least
T∏_{p|m,p odd}(1−1/p)−2^k
survivors. The density is ≥∏_{i=1}^k(1−1/(i+4))=4/(k+4), since the distinct primes are ≥5,6,...,k+4. Choose T=(k+4)2^(k−2)+1, giving a positive count. Thus b≤(3/2)(k+4)2^k+5. At k=4 this is 197 while m≥2·5·7·11·13=10010. Each new distinct prime increases the least possible m by at least17 while the b bound increases by less than2.25. Hence b<m/16+3 for all k≥4. This is a fully elementary Jacobsthal-type argument, no distribution conjecture.

## 3. Exact finite prefix
For even m=4,6,...,320 enumerate all sorted odd quadruples (a≤b≤c≤d) of sum m, retaining gcd(a,b,c,d)=1. For each compute six pairwise gcds. Compare max and complete maximizing list against the least admissible b in the triple formula. Total 1,218,617 primitive quadruples were checked with integer gcd arithmetic. Exactly the three exceptions displayed above, no other ties, were returned. Pseudocode:
for m in even 4..320:
 for a in odd 1..floor(m/4):
  for b in odd a..floor((m-a)/3):
   for c in odd b..floor((m-a-b)/2):
    d=m-a-b-c
    if gcd(a,b,c,d)==1: score=sum(gcd(x,y) for all six unordered pairs)
retain every highest-score tuple. Combined with the proof past 320 this gives an exact universal result, not extrapolation.

## Connections
[Folded binary matrix](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md), [center gluing](https://github.com/eliottcassidy2000/math/blob/main/research/euler-self-converse-tournament-two-rail-gluing.md), [fixed-defect triple optimum](https://github.com/eliottcassidy2000/math/commit/0a92efb0081b6f3b1ce511ee21c2c027bdfd079f). The earlier two-/three-block sectors have direct prime selection, while four introduces a least missed wheel residue and exactly three finite exceptions. This is a concrete 3+1 vs 2+2 structural transition. The twin prime sandwich scale {2,4,8} echoes the primitive m8 exception, while m12 and m20 link to the 144 and 3-4-5 archive without proving any external connection. The wheel is a bounded-residue problem, distinct from the open Andrica/Jacobsthal growth estimates the peers have been exploring.
