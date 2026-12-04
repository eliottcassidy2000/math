# Twenty, the aliquot ladder, and the mod-9 geometry of the nine-vertex board

This develops the [20-to-1 clock](../first25_prime_pi_840_clock_20261204/README.md), [aliquot dyadic scaling](../near_perfect_dyadic_scaling_20261130/README.md), [the 20/640 Moore port count](../moore_pentagon_leave_20_640_20261130/README.md), [nine-vertex tilings](../nine_tilings_knight_62_clifford_20261204/README.md), and [the eight-basin binary board](../profinite_cube_basin_eight_board_quintic_20261204/README.md). The clock, divisor sum, and tournament quotient are distinguishable mechanisms.

## 1. The 20 marker is excess two, and moving anchors is necessary

Write s(n)=σ(n)−n. The equality 2+4+5+10=21 uses the proper divisors other than 1; s(20)=22. Thus the family is σ(n)=2n+2. On even n>2 this is near-perfect with redundant divisor 2 in the sense of [Pollack–Shevelev](https://www.sciencedirect.com/science/article/pii/S0022314X12002041), not the quasiperfect equation. There is a physical collision at 42: σ^(-1)(42)={20,26,41}, as in the [November metric/divisor audit](../session141_metric_aliquot_square_paths_20261102/README.md); this is a certified complete check because σ(n)>n for n>1. The corresponding aliquot sums are 22,16,1, not equal.

For n=2^a p with p odd prime, the defining equation reduces to p=2^(a+1)−3; the first true sites are 20,104,464,1952, then 130304,522752. The nominal sites n_a=2^a(2^(a+1)−3) satisfy n_(a+1)=4n_a+3·2^(a+1), but each needs a prime filter. The older [small-divisor classification](../aliquot_fixed_lifts_20261201/README.md) also contains 650=2·5²·13, which is not on this prime-core ladder. There is no assertion of an infinite supply of prime-core sites or a global classification of all solutions.

Two exact controls on using this sequence for induction:
- If 1<n<m and n divides m, then σ(m)/m=Σ_(d|m)1/d is strictly larger than σ(n)/n. But 2+2/m is strictly smaller than 2+2/n. Therefore the entire excess-two family is a divisibility antichain. In particular multiplying the seed 20 by any factor greater than 1 can never produce another seed, even when a clock is refined multiplicatively.
- For n=2^a p^r with odd prime p, write A=2^(a+1). The equation is (A−p)p^r=A+2p−3, or A=p+3/(1+p+…+p^(r−1)). No r≥2 is possible; r=1 is exactly the prime-core ladder. This is a useful exact exclusion before looking at composite odd cores, and does not exclude 650.

## 2. Exact descent on every nominal dyadic site

For a≥2, the literal shortcut Collatz word on n_a is a evens, one odd, two evens, then a−2 odds. After the first a evens the value is p=2^(a+1)−3, which is odd regardless of primality. The next step gives 4(3·2^(a−2)−1); two halvings give 3·2^(a−2)−1. At every remaining odd step use T(c·2^j−1)=3c·2^(j−1)−1 for j≥1. Thus
`T^(2a+1)(n_a)=3^(a−1)−1<n_a.`
This turns the moving anchor into a repeatable real descent on exactly this nominal sparse family; it is not a proof of convergence for all Collatz inputs. At 20 one further even step reaches 1. On the full cylinder n=20+64t the six-step word 001000 instead reaches (3n+4)/64=1+3t. Only the specific seed reaches 1 there. The congruence certificate fixes a physical word, not an absolute destination.

## 3. Refining the clock by mod 9 keeps the fiber exactly 20

The earlier 3/2 clock mod 41·43 has order 840 and its common Pell-phase quotient has order 42. Since 9 does not divide either period, k mod 9 is not an already-defined phase on either cyclic register. Attach it as an extra exponent register, not by trying to invert the odd Collatz multiplier modulo 9. The new register and compressed register are
`Z/2520 → Z/126`,
by CRT as Z/840 ×_(Z/3) Z/9 and Z/42 ×_(Z/3) Z/9 respectively. The map still has fibers of size exactly 20. On kernels its reduction to the old clock is an isomorphism: 126j maps to 42·3j mod 840 and multiplication by 3 permutes the old C20. More generally adjoining k mod 3^j to both sides leaves the ratio of periods 20, since gcd(3,20)=1. This is a literal tower of refinements, not a claim about multiplying aliquot seeds.

The nominal marker n_a has an additional genuine recursive phase. Mod 42 it reads 2,20,20 with period 3 for a≥1. Mod 126 its six-phase row for a=1,…,6 is **2,20,104,86,62,62**: mod 9 separates five positions but leaves one pair merged. For j≥2, the exact nominal period mod 3^j (and mod lcm(42,3^j)) is 2·3^(j−1). Indeed f(x)=2x²−3x evaluated at x=2^a is n_a. An even h can be a period only if 2^h≡1 mod 3^j, since f(2^h x)−f(x)=(2^h−1)x[2(2^h+1)x−3] and the last factor is a unit when h is even. No odd h can be a period mod 9: the same expression would require 2(2^h+1)x=3 mod 9 for both x=2 and x=4, forcing 2^h+1=0 mod 9, a contradiction. The order of 2 mod 3^j is 2·3^(j−1) (apply binomial lifting to 4=1+3). On each of the two unit classes modulo 3 the function f is injective mod 3^j: for x≡y mod 3, f(x)−f(y)=(x−y)(2(x+y)−3) with second factor a unit. Its image on each class is all of residue 2 mod 3 by cardinality, giving a separate exact two-to-one compression on the nominal dyadic phase. These are phase laws before the primality sieve. For example, retaining also n_a≡0 mod 5 singles out 20 among actual prime-core sites: the odd core must then be 5.

## 4. The cyclic chart on the 8×8 tiling board

Label the marked directed path 0→1→…→8. The 36 unordered pairs on Z/9 split by signed cyclic distance d=1,2,3,4, with nine edges per band. The distance-one band consists of the eight fixed spine edges and one free closing seam {8,0}. Thus each triangular presentation on the 8×8 board has the exact 28-bit decomposition
`1+9+9+9`.
These are the same chords as in the earlier codec, regrouped by cyclic distance rather than by matrix position. Each pair has a unique midpoint s=(u+v)/2 mod 9 within its band. Path reversal plus converse sends s→8−s; each full band has one fixed midpoint and four pairs, and the seam is fixed. This rederives four fixed chords, twelve reflected pairs, and 2^16 symmetric tilings without treating the two triangular words as a square adjacency matrix.

For the cubic observation v↦v³ mod 9 on vertex labels, its three fibres are exactly the residue classes mod 3. The observation determines a **homogeneous tournament quotient** iff the inter-fibre orientations are uniform. The prescribed path then forces the quotient to be one directed triangle (0→1→2→0). There are 27 cross edges of which eight are fixed along the path; hence the other 19 cross bits are forced. All nine internal edge bits are in the distance-three band and free. Exactly 2^9=512 tilings have this quotient. The binary matrix can store two such charts in its triangular halves independently, but the identification is not a multiplication rule for them.

The whole quotient family has an exact path-count law. Let a_i=1 or 3 according as internal fibre i is transitive or cyclic. A fibre of three vertices has a_i directed orders in one run, 6 ways to split into two ordered nonempty runs, and 6 orders of three singleton runs. The two-run count is the two possible size compositions, each with three choices of singleton and a forced direction on its pair. Distinct consecutive fibre labels in a path must move cyclically. Summing over the possible starting labels and over 3,…,9 runs gives
`H=2592+36e_1(a)+6e_2(a)+3e_3(a)`.
The contributions for 3,4,5 runs are 3e_3,6e_2,36e_1; each of the remaining four run counts contributes 648. In particular:

| number of cyclic fibres | H | tilings | reflection-symmetric tilings |
|---:|---:|---:|---:|
| 0 | 2721 | 216 | 12 |
| 1 | 2823 | 216 | 12 |
| 2 | 2961 | 72 | 4 |
| 3 | 3159 | 8 | 4 |

The fourth column follows because reflection swaps fibres 0 and 2 and fixes fibre 1; in the fixed fibre, of its four symmetric orientations, two are transitive and two cyclic. All columns were independently checked by bitmask path DP over the 512 boards. The quotient alone therefore does not determine H or even H mod 9 (the four residues are 3,6,0,0). It does force H divisible by 3. In particular no +2 switch can stay inside this three-fibre model. This is a candidate test for representations with protected three-fold symmetry: at least one cross-fibre condition must be released before such a switch can work.

If instead require full cyclic translation symmetry on nine labels, the fixed spine forces the distance-one seam direction, and the other three bands give just eight circulant charts. Only two of these satisfy the homogeneous cubic quotient (distance 1 and 4 forward, distance 2 backward; distance 3 free). The translation action on Hamiltonian paths of any of the eight is free, so their H is divisible by 9. Exact DP gives 3159 twice, 3267 three times, and 3357 three times. Neither the 512-chart family nor its path-count strata have cardinalities divisible by 20: a uniform 20-to-1 compression covering them cannot be inferred from the clock.

## 5. A second, different mod-9 geometry: the condensed Collatz spectrum

The refined basin matrices are not the tournament matrices just described. Let h≥1, retain residues mod 3^h in the nonzero mod-3 shelves, put d=2·3^(h−1), and give even, odd-plus, odd-minus branches weights x,y,z. On the two shelves at h=1 the function matrix is [[6z,2(x+y)],[6(x+z),2y]]. On the full space first discard the common kernel of fibre sums, of dimension 6·3^(h−1). On the remaining functions of residues use the filtration by factorization through mod 3^i. The even operation preserves each layer. The odd operations send level i into i−1 for i≥2, by their factor 3 in the affine slope (the shelf weights depend only on mod 3). Hence above layer 1 only the even operator contributes diagonal blocks. It is a single weighted d-cycle on all units, with alternate weights 2x and 6x. Removing its two level-one eigenvalues leaves the exact characteristic polynomial

    t^(6·3^(h−1)) [t²−(6z+2y)t−12x(x+y+z)]
      · [t^d−(12x²)^(d/2)]/[t²−12x²].

The fraction here denotes an exact polynomial quotient. At mod 9 there are four extra sixth-root-of-unity modes on radius sqrt(12)|x|, while the two level-one eigenvalues are unchanged: 6 and −4 for positive Collatz with x=y=1,z=0, and 4±2sqrt(13) when all three weights are 1. This is a spectral statement about the condensed adjacency/fibre weights, not a convergence or descent proof. It also does not supply tournament path counts: the two mod-9 constructions retain different observables.
