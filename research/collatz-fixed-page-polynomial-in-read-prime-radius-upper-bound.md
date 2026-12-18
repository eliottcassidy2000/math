# A singly exponential size bound for universal Collatz chord pages

The [fixed-page selector](./collatz-chord-one-fixed-page-programs-all-tournaments.md) synchronizes all desired tournament reads on one integer circle, but forcing a separate residue at every smaller prime can make the page very large. A lower-bound sieve replaces that primorial-sized step. There is an unconditional construction in the same least-prime model with

    log R = O(L + m^4 log(2m)),

for m labelled vertices and L shared binary bits of the Collatz triples. In particular the dependence on the maximum read prime is polynomial, not exponential. This is an upper bound in the original selector model; it does not close the gap to the [necessary least-prime sieve height](./collatz-fixed-page-half-dimensional-sieve-height-surcharge.md).

## One quantitative stencil and read-prime bank

Take E=binom(m,2) private primes congruent to 3 mod 4, greater than 2m+1, all of size O(m² log(2m)) by the prime number theorem in this fixed progression. Set P to the product of their squares. At the private prime of ij impose a repeated stereographic parameter class for i,j mod that prime but a difference of exact valuation one mod its square, and separate all the other classes and negative reciprocals as in the [fixed-circle programming theorem](./chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md). Choose a common real parameter denominator d≡1 mod P with d≪mP. Place a_i/d in m disjoint ordered subintervals of one open octant, each of width ≫1/m, with the prescribed CRT classes; taking the implied constant in d large ensures the residue has a representative in every interval. Thus each integer a_i is O(d), and D_i=d²+a_i².

Choose the stencil radius R₀=∏D_i. The integer determinant of two stencil points is
     
    2d (a_j−a_i)(d²+a_i a_j) · (R₀²/(D_i D_j)).

All primes needed to price it are therefore in the support of 2d, the D_i and the two small integer factors for each pair. The modulus programming all determinant symbols and excluding radius divisors can be taken as 24 times the odd squarefree support of those integers, apart from 3. Its logarithm is O(m² log d)=O(m^4 log(2m)); retaining the factorized stencil avoids unnecessarily bounding by the product of all large determinants. For each target T prescribe q≡7 mod 12 and consistent signs on the support, using the private-prime columns to handle all independent prescriptions. The [Linnik least-prime bound, in Xylouris's effective formulation](https://arxiv.org/abs/0906.2749) supplies q_T with log q_T=O(m^4 log(2m)). All q_T are prime to R₀. Let Q be their maximum (or 20 if larger).

## Hitting a least-prime residue without a primorial

Take b=max(1,ceil(L/2)). For any named q=q_T first impose k≡0 mod 3·2^b, integrality of (3k²+1)/7, and the q-divisibility test on this quotient. If q≠7, choose a root of 3k²+1 mod q and a lift of a root mod 7 that is not a root mod 49 so 7 does not divide the quotient. If q=7 choose the unique root lift mod 49 instead. This gives one root class of period A_q≪2^b q whose only prime divisors are 2,3,7,q. By the [least-endpoint-prime calculation](./heraclitus-collatz-endpoint-least-read-prime-still-universal.md), the remaining primes below q that could be the least read prime are exactly those ≡7 mod 12 other than 7, and each excludes two classes of the integer parameter j in k=k₀+A_q j.

In **any** interval of N consecutive j values, avoiding these classes is possible when N≥Cq^{s+2}, for fixed absolute constants s,C. To see this, apply the lower fundamental lemma of the sieve at level q^s (use sufficiently large fixed s), with local weights g(p)=2/p on the stated progression and zero on the other primes. The dimension bound and product ≍1/sqrt(log q) follow from [Williams's Mertens theorem in arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf). For a supported squarefree modulus d₁ the exact CRT count is N·2^ω(d₁)/d₁+O(2^ω(d₁)), uniformly in the interval and in b. The sum of remainders through q^s is O(q^s(1+log q)) by 2^ω(d₁)≤τ(d₁), smaller than the positive main term N/sqrt(log q). The case of bounded q can be absorbed into C. This is the usual lower-sieve estimate for dimension 1/2; see [Friedlander–Iwaniec's semilinear sieve formulation](https://projecteuclid.org/journals/acta-mathematica/volume-202/issue-1/Hyperbolic-prime-number-theorem/10.1007/s11511-009-0033-z.pdf), or Iwaniec's [lower sieve weights](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf). No assertion of primality of the endpoints is needed.

## One actual radius for every target

Take R=R₀·2^j at least C'4^b Q^{2s+6}, using the least such dyadic multiple. Multiplication by 2^j preserves every determinant symbol at the odd named q_T (it scales determinants by a square), so there is no need to impose a separate congruence on the radius for all D=2^E primes. Each fixed interior root band [sqrt(6R/5),sqrt(7R/5)] now contains ≫sqrt(R)/A_q consecutive j addresses for q, enough for the lower sieve. The triple
     
    ((8k²−9)/21,(4k²−1)/7,(3k²+1)/7)

is the marked positive (1,2) Collatz triple in the strict chord cap, with least read prime q. Its coordinate residues are the same for all selected k mod 2^L. This follows from the original direct checks on the (1,2) triple and b≥ceil(L/2). Taking logarithms proves the stated bound.

What changed: the [original one-page construction](./collatz-chord-one-fixed-page-programs-all-tournaments.md) proves existence by one giant CRT progression per mark; here the interval contains many acceptable classes and the sieve keeps their total mass. The [lower height surcharge](./collatz-fixed-page-half-dimensional-sieve-height-surcharge.md) uses the same prime family in the opposite direction. The [three shared Gaussian factors](./gauss-circle-shared-radius-three-factor-dyadic-collision.md) concern sharing a stencil scale, and the [Golay-style physical audit contrast](./first25-verify-physical-edge-sensors-after-noisy-frame.md) concerns timing of a named read, not its least-prime condition. This only prices programming already existing tournaments, not the missing Chan–Pak values.
