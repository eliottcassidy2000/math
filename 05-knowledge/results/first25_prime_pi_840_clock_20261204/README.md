# The first 25 primes: three π readings and an 840-to-42 clock

This retrieves the [five prime-support packets](../prime_lane_ports_five_groups_20261102/prime_groups.md), the [equal rank quintiles](../first25_spread_target_returns_20261116/QUINTILES.md), the [first-25 graph atlas](../cubic_ogg_cycle_ports_20261130/OGG.md), the [41–43 atlas](../forty_one_forty_two_forty_three_atlas_20261204/README.md) and [the Machin return moves](../chanpak_repeatable_minus_machin_20261118/README.md).

## 1. The old 25 labels support several different partitions

The five prime-support packets, not equal rank quintiles, are:

| packet | primes | role |
|---|---|---|
| G1 | 2,3,5,7,11,13 | primes in Fi22 |
| G2 | 17,19,23,31,47 | new prime divisors in the Baby Monster |
| G3 | 29,41,59,71 | new prime divisors in the Monster |
| G4 | 37,43,53,61,67 | first five outside the Ogg set |
| G5 | 73,79,83,89,97 | last five below 100 |

The first three are Ogg's fifteen ([Duncan–Ono](https://www.sciencedirect.com/science/article/pii/S0022314X15002048)). These are successive prime-support differences, not subgroup quotients. The third equal *rank* quintile is (31,37,41,43,47); 41 and 43 are ranks 13 and 14 in the same row, but belong to different support packets. The actual square-sum graph on the first 25 primes gives 41 the contacts 23 and 59 via 64 and 100, and isolates 43; its first later contact is 101 via 144. This is not the graph on the integers 1..25.

Two quadratic norm tests cross the packets differently:
- The Gaussian split primes in the bank are 5,13,17,29,37,41,53,61,73,89,97. The five Ogg entries are 5,13,17,29,41.
- The split primes for D=−163 in the bank are 41,43,47,53,61,71,83,97. The three Ogg entries are 41,47,71. This is not the Ogg test in disguise.

The latter list follows directly from Euler's norm. The maximal order has generator w=(1+sqrt(−163))/2, and N(a+bw)=(a+b/2)²+163b²/4. A reduced primitive positive form of discriminant D has |b|≤a≤c and a≤sqrt(|D|/3); for −163 checking a≤7 gives just (1,1,41), so the class number is one. Every split rational prime therefore occurs as a prime norm. For a prime ≤97 a nonreal norm must have |b|=1, because |b|≥2 already gives norm at least 163. The candidates are a²+a+41 for a=0,…,7, exactly the eight primes above. In particular 41 and 43 are successive nonreal norms and 42 is not a norm (also, 2,3,7 are all inert here).

On the modular side the original curves X_0(41), X_0(43) both have genus 3. Their Fricke involutions fix 8 and 4 points, respectively, so their quotient genera are 0 and 1. This recovers the [September class-number audit](../ogg_triangular_chowla_20260927_audit.md) by the fixed-point formula: h(−164)=8 and h(−43)+h(−172)=1+3=4. These are primitive form counts, not all reduced forms. See the [Atkin–Lehner fixed-point table](https://doi.org/10.1108/AJMS-01-2021-0001). This is why the two norms need not behave alike on the Ogg test.

## 2. The two prime clocks recombine to exactly 840

For p>3 the square character of 3/2 in F_p is (6/p). At 41 it is nonsquare and has order 40; at 43 it is square and has order 21. These orders are checked by 22^20=−1, 22^8!=1 mod 41, and 23^21=1, 23^3=41, 23^7=6 mod 43. The phases are coprime, so CRT gives
`ord_(41·43)(3/2)=lcm(40,21)=840`.
The modulus 1763 is 42²−1 and its units have order 1680: this particular orbit occupies exactly the index-two subgroup consisting of all units mod 41 and the squares mod 43. The 840 is structurally a period here; its separate occurrence as the area of (15,112,113) is a comparison, not a derivation of either fact from the other.

The square-star Pell multiplier λ=5+2√6 has a different explanation for the same *local* state count. Mod 41 the norm-one torus is nonsplit of order 41+1=42; mod 43 it is split of order 43−1=42. In the two quadratic algebras the powers of λ are:

| p | λ^6 | λ^14 | λ^21 |
|---:|---|---|---|
| 41 | 15+16√6 | 20+28√6 | −1 |
| 43 | 29+22√6 | 21+39√6 | −1 |

Since λ^42=1 in each case, the three tests prove order exactly 42. Both therefore fail the odd-order test for a zero in the [square-star root sequence](../central_polygonal_square_star_two_pell_clocks_20261204/README.md), even though 41 is Ogg and 43 is not.

There is an exact compression from the 840 states of the joint 3/2 clock to the 42 states of the simultaneous Pell phase. From (3/2)^k mod 41 keep just its Legendre sign (k mod 2); from (3/2)^k mod 43 keep k mod 21 (the position in the square cycle). CRT recovers k mod 42 and hence both λ^k values. This is a cyclic group quotient with kernel of size 20. In particular the 42-phase needs only one bit from 41, not its full 40-state clock. Neither the Ogg test nor the sign of the Gaussian symbol suffices to replace it.

## 3. Euler products: the same two primes almost cancel in one π formula and reinforce in the other

By the [imaginary quadratic class-number formula](https://jvoight.github.io/quat-book-v1.0.5.pdf#page=427), π=4L(1,χ_−4)=√163·L(1,χ_−163). Use Euler factors in increasing prime order at s=1. The 41 and 43 factors multiply to

    χ_−4:    (41/40)(43/44) = 1763/1760 = 1+3/1760.
    χ_−163:  (41/40)(43/42) = 1763/1680 = 1+83/1680.

This is an exact difference between a split/inert pair and a split/split pair. In general twins m−1,m+1 with signs +1,−1 contribute 1+3/(m²−4), whereas two +1 signs contribute 1+(2m−1)/(m(m−2)). The first pair cancels at order 1/m; the second reinforces.

The following factors are finite products, not certified tail bounds. The multipliers for the five packets G1,...,G5 are
- χ_−4: 0.814615885, 0.917566342, 1.029414889, 1.025491354, 1.010960320.
- χ_−163: 0.310329861, 0.851076027, 0.988238294, 1.017780892, 0.985236478.
After weighting by 4 or √163, the 25-prime approximants are 3.190853749 and 3.341505511, respectively. The absolutely convergent ζ(2) product on the same bank gives sqrt(6·Π(1−p^(−2))^(−1))=3.138737195, a strict underestimate. Product regrouping within the finite bank is exact; no arbitrary infinite rearrangement is implied.

## 4. Gaussian angle and π: 41 is the closest Ogg diagonal, and the old fourth-angle exception is Machin

Write a split prime as p=a²+b² with a>b>0. Then π/4−arg(a+ib)=arctan((a−b)/(a+b)). On the five Gaussian-split Ogg primes, the least positive ratio is 1/9, from 41=5²+4²:
`π/4=arctan(4/5)+arctan(1/9)`.
On all 25 primes the closest split Gaussian prime is 61=6²+5², outside Ogg, with π/4=arctan(5/6)+arctan(1/11). These are exact angular corrections; if the main angle is available, the second arctangent is bounded efficiently by its alternating series. The squares (5+4i)²=9+40i and (6+5i)²=11+60i recover the consecutive-side triples having hypotenuses 41 and 61.

More strikingly, the earlier [unique fourth-power branch exception](../sharp_physical_handoff_angular_boundary_20261204/README.md), inherited from [Cohn's lemma](https://www.cambridge.org/core/journals/glasgow-mathematical-journal/article/perfect-pell-powers/FC63F15647E84273C77B910D003C0192), literally yields Machin's formula. The exact Gaussian powers are
`(5+i)²=2(12+5i),quad (12+5i)²=119+120i=(1+i)(239+i)/2`.
Taking arguments gives 4 arctan(1/5)−arctan(1/239)=π/4. Squaring 119+120i gives −239+28560i, hence the fourth-angle triangle (239,28560,28561). The full Gaussian norm support of the two arctangents is {2,13}, as 5²+1=2·13 and 239²+1=2·13^4, although 239 itself lies far outside the bank. Thus the uncommon geometric branch return and the rapidly converging angle correction are two readings of the same identity.

## 5. Keep the two CM series separate

The Ramanujan 1103/396 series is the specialization at modular parameter 58 in the [Borwein–Borwein derivation](https://www.cecm.sfu.ca/~pborwein/PAPERS/P40.pdf). The [Chudnovsky series](https://pmc.ncbi.nlm.nih.gov/articles/PMC298242/) is the one coming from discriminant −163; see also the [comparison and explicit CM evaluations](https://doi.org/10.1007/s11139-026-01352-2). The denominator parameters have prime support within the old Ogg layers: 396=2²·3²·11, 9801=3^4·11², and 640320=2^6·3·5·23·29. The Ramanujan linear coefficient 26390=2·5·7·13·29 has this property too, but 1103 does not. Likewise 744=2³·3·31; the appearance of those primes in named constants does not prove a moonshine origin for either formula.

At the −163 CM point τ=(1+i√163)/2 the singular modulus is −640320³. Writing E=exp(π√163), the q-expansion gives E=640320³+744−196884/E+O(E^(−2)). The first correction is the coefficient 196884=196883+1 that occurs in the usual moonshine observation, independently of the 41/43 norm formulas. Consequently log(640320³+744)/√163 is an approximation to π with positive leading error about 2.23735·10^(−31). The first-25 Euler products, Gaussian angle formulas, and CM formula approximate the same π but for different mathematical reasons.
