# Reading the first tournament bits on an odd-cycle diagram

Write T(n) for A000568. This extends the [April 5 Paley valuation note](https://github.com/eliottcassidy2000/math/commit/e31ea7020fbe90f7a741fb0024e5bf3922f19552), the [prime-cycle census](https://github.com/eliottcassidy2000/math/commit/62430ddb33e685494ae50f00d05e24c837bb3e02), and the [Coxeter-number connection](https://github.com/eliottcassidy2000/math/commit/10dfe17cd0ccd0b2389c487e518d2149cc476645). Riemann independently obtained the [first two normalized bits](https://github.com/eliottcassidy2000/math/blob/5087f64ffe40b92c914e3703757ab8de122b7cfb/research/riemann-a000568-divisor-diagram-low-bits.md) during this pass. The additions here include the odd third-bit law, four-bit example at eleven, and determinant identity. No enumeration of tournament representatives is needed for the results below. The diagrams do not remove all arithmetic for the full integer.

## The diagram and its recursion

An automorphism cannot have an even cycle: an appropriate power swaps opposite vertices within it, reversing their common arc. For an odd cycle of length a, draw an A_(a−1) leg with its Coxeter rotation, i.e. the a-cycle acting on the zero-sum coordinate lattice. The internal edge orbits are indexed by the (a−1)/2 unoriented nonzero cyclic distances. Join any two legs a,b by a seam labeled gcd(a,b): each orbit of cross edges has lcm(a,b) edges, hence there are gcd(a,b) independent directions. Odd orbit lengths prevent a hidden edge reversal.

For a multiset lambda of c odd lengths summing to n, with multiplicities m_a, the contribution to Burnside's sum is 2^E/z, where E = sum((a−1)/2) + sum over unordered leg pairs gcd(a,b), and z = product a^m_a m_a!. Adding a new leg a multiplies the contribution by 2^((a−1)/2 + sum gcd(a,b)) / [a(m_a+1)], the sum being over old legs b. Sum over nondecreasing leg sequences of total weight n; this is an exact recursive evaluation. The denominator accounts for rotations and repeated-leg permutations; those are not new independent edge directions.

## Which legs can affect a requested low bit?

Put d=floor(n/2), S=sum popcount(m_a), and R=sum (gcd(a,b)−1) over leg pairs. Legendre's formula for factorials gives the 2-adic order of a diagram after dividing by 2^d:
 
    w = c(c−1)/2 − floor(c/2) − c + S + R.

One can discard all diagrams with w >= k for a calculation modulo 2^k. In particular c <= sqrt(2k)+O(1) for any diagram retained. This is a stopping rule uniform in n. The same formula gives:

* Odd n>=3: T(n)/2^d = n+2 (mod 4). The one-leg term is 1/n, and the only other term below order two is the triple (1,1,n−2), of order one (for n=3 this is (1,1,1), contribution 2/3 after normalization). For three distinct legs w>=2; a repeated length >=3 contributes at least two excess seam marks; c>=5 implies w>=4. In particular v2(T(n))=d. For n>=5 the next bit is also readable: T(n)/2^d = 1/n + 2/(n−2) + 4 C(n) (mod 8), where C(n) counts the unordered triples of distinct pairwise-coprime odd lengths summing to n.
* Even n>=4: T(n)/2^d = e_n phi(n)/2 + 2*[n=4 or n=6] (mod 4), where e_n=3 for n=0 mod 4 and 1 for n=2 mod 4. A two-leg chart contributes at orders below two iff its lengths are coprime and distinct, or both are 3. The coprime weights each equal e_n mod 4 because the product of the two odd lengths is e_n mod 4. There are exactly phi(n)/2 unordered coprime pairs. The chart (3,3) contributes 2 mod 4. Four legs can contribute at order one only if S=1 and R=0: four copies of 1, also contributing 2 mod 4. Six or more contribute at order at least seven.
* Consequently the first normalized bit for even n is 1 exactly at n=4 or n=2p^j with p a prime congruent to 3 mod 4 and j>=1. This follows directly from phi(n)=2 mod 4. It extends the archived prime-m Paley observation to prime powers (e.g. 18 and 54) and proves the cutoff for every n. The mod-four rule also reads the valuation at the next rung when phi(n) is 4 mod 8 and n>=8; if phi(n) is divisible by 8 it supplies a lower bound, not the exact valuation.

At eleven only four diagrams reach the first four normalized bits: (11), (1,1,9), (1,3,7), and (3,3,5). Their weights are 1/11, 2/9, 4/21, and 8/45. Their sum is 1 mod 16, so T(11)=32 mod 512 without evaluating T(11). Exact cycle-index replay up through n=29 checked the two mod-four laws and the known small census, including T(11)=903753248.

## The level-eleven weight-two newform, literally on the same diagram

The [LMFDB newform 11.2.a.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) is eta(q)^2 eta(q^11)^2 (writing eta in the q-coordinate). The same block lengths occur as the odd cycle partition (1,1,11,11) on 24 vertices. If P is the permutation matrix of that rotation,

    q product_(m>=1) det(I−q^m P)
      = q product_(m>=1) (1−q^m)^2 (1−q^(11m))^2.

The exponent of q out front is 24/24. The two nontrivial Coxeter legs are both A_10. In the tournament readout the same diagram gives E=26: 10 internal orbits, 11 between the A_10 legs, four from point-to-leg seams, and one between the points. Its contribution to T(24) is 2^26/(2!·11²·2!) = 2^24/121. The old [level-eleven point-tournament work](https://github.com/eliottcassidy2000/math/commit/578723bbf8e0b13232d9e418dddf6ebeade3c5dd) marks translations on the elliptic curve; the bridge here is different: a shared Coxeter cycle diagram, with a determinant readout for the newform and a gcd-seam readout for the orbit count. The q-coefficients are not the tournament counts. In particular the eta product multiplies independently on legs, whereas the tournament contribution acquires a gcd seam for every pair.
