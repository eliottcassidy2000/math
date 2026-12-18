# One infinite squarefree carry tower for each Armstrong twin orientation

The [orientation lock](https://github.com/eliottcassidy2000/math/blob/cba357ac191ef52df32b50efba249cb7fbdcdc6f/research/armstrong-double-twin-companion-orientation-lock.md) gives arbitrarily large finite packets by reusing a carry prime. Here one sequence of **distinct** carry primes supports all levels, even with all digits squarefree. The same sequence supports an upward tower and a separate downward tower.

Write A(k)=4(k²+1)² and take the primary values A−5,A−3. A digit d adds A+d² and A+d²+ε, with ε=+2 when 3 does not divide d and ε=−2 otherwise. Its carry is d | 2k²+1. There exist increasing primes q_j (j≥1) such that the upper digits q_j and lower digits 3q_j each have the following properties:
* Every finite subset is admissible on a fixed CRT progression for its carries. The initial-segment progressions can be nested.
* More strongly, for each orientation there is one profinite parameter k in the product of the Z_p such that every carry holds and every required value is a unit at every p. No ordinary integer realizes all these carries.

## Construction and proof

Choose q_j larger than 16(j+1), 37, and all (3q_i)²+3 for i<j. Require q_j≡1 modulo 8, all preceding q_i, and every prime at most 16(j+1). Dirichlet's theorem gives each choice in the residue class 1 of the combined modulus. Alternatively for this particular class, if a prime divisor of the cyclotomic polynomial Φ_M(t) is taken at a sufficiently large multiple t of M and the primes below the required bound, that divisor is new: Φ_M has constant term one, and modulo the divisor the roots of X^M−1 are simple, so t has multiplicative order M.

Fix a sign; the reference digit is 1 for + and 3 for −. At the prime q_i, choose a simple root of 2k²+1, possible since q_i≡1 mod8, and lift it in Z_(q_i). Here A=1 modulo q_i; the two primary residues are −4 and −2. Digit i is zero there, with resulting residues 1 and 1+ε. Earlier companion values at A=1 are positive and smaller than q_i, and later digits are equal to the reference digit modulo q_i, with residues (2,4) or (10,8). Therefore none is zero. At 3 the lower tower takes a simple root k≡1, and every lower digit vanishes mod 3; the upper tower has every digit equal to 1 mod 3 and takes k≡0.

For any other prime p≤32, all digits reduce to the reference. Here is a direct replay (smallest admissible residue k in each column, including the lower carry at 3):
```
p    upper lower
2      0      0
3      0      1
5      1      0
7      1      0
11      0      2
13      0      2
17      0      0
19      0      0
23      0      0
29      0      0
31      0      0
```

For a noncarrier p>32, only indices j with 16(j+1)<p can differ from the reference. Let e be their number, so e<p/16. The union of all bad residues, even for the infinite list, is contained in the roots of the four reference quartics and at most two extra quartics per exceptional index. All have leading coefficient 4, so it has size at most 16+8e < p. Choose any remaining residue and lift arbitrarily. This proves the profinite assertion simultaneously for the entire family. For finite initial segments, impose only the finitely many carry residues from these choices; those progressions are nested, and substitution away from the imposed carry primes is bijective modulo the testing prime. The infinite intersection misses the diagonal integer lattice, since for an integer k the positive integer 2k²+1 has finitely many prime divisors.

The odd-square spacing also ensures the polynomial values are formally distinct across companion pairs, even after the ±2 shift. Here the conclusion is *admissibility*, not simultaneous primality. If Bateman–Horn holds for these fixed finite quartic lists on the carry progressions, each finite level has infinitely many usable positive parameters (the [orientation-lock note](https://github.com/eliottcassidy2000/math/blob/cba357ac191ef52df32b50efba249cb7fbdcdc6f/research/armstrong-double-twin-companion-orientation-lock.md) gives the irreducibility check). Nothing here supplies that lower bound or bounds the unmarked triangle deficit.

## Archive crosswalk

- [July rational-jump CRT](https://github.com/eliottcassidy2000/math/blob/513476517759604b92c55e085b2b98a50a6466cb/01-canon/theorems/THM-2520-rational-jump-crt-dichotomy-and-delayed-owner-forcing.md) separates a fixed exceptional prime from the prime-to-that-prime residue calculation. The split here is between each named carry prime (where k is prescribed) and free primes (where one can count vetoes); counting all modulo-p roots indiscriminately would miss the carry.
- [August Grassmann Hensel orbits](https://github.com/eliottcassidy2000/math/blob/872099ff4f0c409466f950b4f18e8818765acf39/01-canon/theorems/THM-3439-near-identity-grassmannian-hensel-orbit-law.md) checks a first layer before transporting to higher depth. The analogue here is the nonzero derivative 4k and the verified unit residues; it is a scalar Hensel lift, not a Grassmannian orbit claim.
- [November modular 7–8–9 wheel](https://github.com/eliottcassidy2000/math/blob/50435ca181a7f210909b9f7d010efd02bb05fa38/05-knowledge/results/modular_789_bridge_20261116/WHEEL_AND_COVERS.md) separates a fixed-wheel rational orbit from an actual integer orbit. Here even compatible tests at every finite level can leave the integer lattice entirely; the obstruction is infinitely many named carriers, not a bound on the prime gap.
