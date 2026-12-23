# Signed base-power square-sum graphs: Pell components and complete prime graph outside base 2

2026-12-23. Extends [Hardy S223's signed dyadic spider](https://github.com/eliottcassidy2000/each-problem/commit/559561bda005bd150e068aedaf8243c404cc7654). The new graph family has arbitrary base B≥3, vertices P_a=B^a+1,M_a=B^a−1, a≥1, distinct vertices adjacent iff their sum is a perfect square. For B≥3 all these vertices are distinct (an equality across signs would give B^a(B^d−1)=2). We give a complete full-graph classification for bases divisible by four, and an elementary complete prime-induced classification for EVERY non-dyadic base. No assertion of infinitely many prime edges or a Fermat cutoff.

## 1. Full graph when 4|B

Same-sign sums are ±2 mod4, impossible. For opposite signs at exponent a, the sum is 2B^a. This is square iff a is odd and the squarefree kernel of B is 2, equivalently B=2c² for a positive integer c.

At exponents a<b, the opposite-sign sum is B^a(1+B^(b−a)); factors coprime, so both must be squares. For d=b−a≥2, Catalan's theorem says x²−B^d=1 only when B=2,d=3, impossible for B≥4. Cite [Mihăilescu, Primary cyclotomic units and a proof of Catalan's conjecture, J. reine angew. Math. 572 (2004)](https://doi.org/10.1515/crll.2004.048). Thus d=1 and B+1 square. In this case B itself cannot be square, so B^a square exactly when a is even. Both opposite-sign choices occur.

This proves the exhaustive table:
* If B+1 is not square and B is not twice a square: no edges.
* If B+1 not square but B=2c²: disjoint isolated rung edges M_a−P_a for a odd, all others isolated.
* If B+1 square but B not twice a square: for each even a≥2 the two isolated edges M_a−P_(a+1), P_a−M_(a+1); exponent-one vertices isolated.
* If both B+1 square and B=2c²: one isolated rung M_1−P_1 plus disjoint length-three paths for each even a≥2:
            M_a — P_(a+1) — M_(a+1) — P_a.
No infinite star because the dyadic hub M_1=1 is absent. Every nontrivial component has ≤4 sites.

The path bases are EXACTLY B=2c² where k²−2c²=1 with k,c>0, hence k+c√2=(3+2√2)^r, r≥1 (standard Pell unit description). All c are even by the recurrence, so all bases are indeed divisible by4. First B=8,288,9800,332928,... . Base8 is literally the every-third-exponent induced dyadic subgraph of S223: its hub is missing, leaving the three-edge Pell arm. This establishes a family parametrized by the norm-one Pell group, beyond the unique dyadic 8–9 Catalan jump.

For 4∤B, B even≥6, same-sign edges can only involve exponent1: a,b≥2 both powers divisible4. When the larger exponent b is even, B^b+B±2 is strictly between consecutive squares B^b and (B^(b/2)+1)². The only full-graph cases not classified here are same-sign exponent-one/odd-larger-exponent seams for B≡2 mod4; prime classification below does not need to solve them.

## 2. Exact prime-induced graph for ALL B≥3 (elementary, no Catalan)

If B odd, all vertices even, so at most one prime vertex 2 and no edges. If B even≥4, B−1>1 divides every M_a and M_a>B−1 for a≥2; hence only M_1=B−1 can be prime on the minus shore. Every prime plus vertex P_a requires a power-of-two exponent a, because an odd proper divisor of a gives a nontrivial sum-of-powers factorization.

Two distinct prime plus vertices cannot be adjacent. If both exponents≥2, their sum is 2 mod4. If one exponent1 and the other b even≥2, their sum B^b+B+2 lies strictly between B^b and (B^(b/2)+1)² since B+2<2B^(b/2)+1. For an edge M_1−P_b with b>1, the coprime factors B and B^(b−1)+1 must both be squares. But B square would make B^(b−1) square, and no positive square plus1 is square. Therefore only M_1−P_1 can be a prime edge. Their sum 2B is square exactly when B=2c². Both B±1 prime for B>2 then force 3|c: otherwise B≡2 mod3 and B+1>3 divisible by3.

Consequently for every B≥3 the prime-induced graph consists of isolated vertices and AT MOST ONE EDGE. That edge exists iff
                 B=18d²,  d≥1,  and 18d²−1,18d²+1 both prime.
This is exactly the twin-prime-with-square-sum problem (both endpoints >3); conversely every such twin prime pair arises uniquely from its midpoint base B. Their sum is (6d)². This is an exact dictionary, not an infinitude assertion. In particular none of the Pell path bases gives a prime edge, since B+1 is already a nontrivial square.

Finite trial division through d=100 gives 18 prime-edge bases, d=1,2,7,8,12,14,15,29,34,44,51,62,68,76,79,91,99,100. The first two edges are 17−19 and 71−73; B=72 lies in the full graph classification as a disjoint-rung family. The count is finite only.

## 3. A local prime sieve exactly matching the signed mod-eight split

For an odd prime p≥5, forbidden d mod p satisfy 18d²≡±1. The two sets are disjoint. Their total cardinality is
       ν_p= (1+(2/p)) + (1+(-2/p)),
because 18=2·3² and inverse and square factors have unchanged quadratic character. Thus for p residues 1,3,5,7 mod8 the forbidden counts are respectively 4,2,0,2. At p=2,3 none since 18d²±1 not divisible by p. This is the exact wheel density ∏(1−ν_p/p) for any finite prime set by CRT. When enumerating seeds with a fixed finite sieve, retain the exceptional case where one polynomial equals the tested prime itself; otherwise these are the composite-exclusion conditions. They are not evidence of simultaneous primes at arbitrarily large d. Compare the previous offset sieve: one neighbor used ±2 residue classes; here both signs occur simultaneously in a genuine prime pair with a square-sum edge.

## 4. Replays and archive bridges

Exact full-graph checks for B=4,8,...,400, exponents1..8: 12,000 unordered pairs; 82 edges, every one agrees with section1. Use integer square root of each sum; predicted edges use opposite signs, same odd exponent and square2B, or consecutive exponents with lower even and square B+1. All proof arguments independent of the test.

- [September THM-4505 8/9 square-sum threshold](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f) derives the Pell t²−2s²=1 and u²−6s²=1 conditions for the first zigzag. Our disjoint arm topology uses the literal first Pell equation alone; no claim of Hamilton paths in the original full integer square-sum graph.
- [November six-block Pell heights and shifted square labels](https://github.com/eliottcassidy2000/math/commit/f98405d578b177faea301e9fce152b4831f3dfe2) distinguishes modular coverage from actual equality and tests unit orbits. Here every norm-one Pell solution gives a real path base, while the prime thinning is a different arithmetic obstruction.
- [November prime square-sum mod36 partner law and path census](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3) retains true prime endpoints. Our restriction to signed power vertices yields a unique possible prime edge per base and the extra square-midpoint constraint; it is not a statement about path minima on the unrestricted prime graph.
- Hardy's S223 dyadic star exposes the unique exponent-gap3 and exceptional hub; the present classification explains what survives on base changes, and how prime-only geometry reduces to the twin-square subproblem. Hadamard's peer two-slot Pollock trace law is a separate finite prime-field feasibility test and does not supply prime infinitude.

No conclusion on exactly five Fermat primes or unrestricted Pollock.
