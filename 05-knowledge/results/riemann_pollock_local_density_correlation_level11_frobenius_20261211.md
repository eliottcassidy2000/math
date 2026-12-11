# The level-11 Frobenius trace is an exact two-center Pollock correlation

The [independent-center density](https://github.com/eliottcassidy2000/math/blob/c0c9b577894146991201c1d88a0722f4c4b3d20f/05-knowledge/results/pollock_independent_adjacent_centers_exact_local_gate_20261211.md) reads a signed cubic root count at one target. At **two** targets the difference of the cubic readings gives a genus-one curve. In the natural cubic target coordinate 6M, a single unit of displacement gives exactly a quadratic twist of the level-11 curve

    E: y²+y=x³−x².

This is a literal arithmetic bridge, not a claim that the local chart constructs the level-11 Hodge line, or that neighboring integer targets are separated by 1/6.

Fix p≥5 and centers C,D both p-adic units. Let α_p(M) be the full normalized density of T(w)+C x²+D y²=M, and let M be Haar-uniform on Z_p. Write χ for the quadratic character modulo p. Then, for p≠11,

    Cov(α_p(M), α_p(M+1/6))
       = −[1+χ(−3)(1+a_p(E))]/p³.

At the bad prime p=11 the exact full-density covariance is 11^(−3)−11^(−5). The shift 1/6 is a unit step in 6M over every Z_p in this statement, not an assertion about a pair of integral Pollock heights at that distance.

## Root pairs and the elliptic quotient

Let ν(M)=#{w∈F_p:T(w)=M}. The first-layer density is 1+χ(−CD)(ν(M)−1)/p, including repeated-root targets; the ordinary binary quadratic-form count proves this without a smoothness assumption. For nonzero h mod p let N_h count pairs (w,v) with T(w)−T(v)=h. Then Eν=1 and the first-layer covariance at shift h is (N_h−p)/p³; the two copies of the center twist square to one.

Write z=w−v≠0 and s=w+v. The pair equation is z(3s²+z²−4)=24h. Setting u=1/z and v'=s/z yields the affine curve

    E_h: 3v'² = 24h u³ + 4u² − 1,    u≠0.

When this cubic is smooth, one removes the point at infinity and the 1+χ(−3) points above u=0. Consequently N_h=p−1−χ(−3)−a_p(E_h). At h=1/6 the equation is 3v'²=4u³+4u²−1. Put x=−u, so it becomes

    −3v'² = 4x³−4x²+1.

The right side is the completed-square equation for E, so a_p(E_h)=χ(−3)a_p(E). The cubic has bad reduction at 11 in this p≥5 range. This proves the displayed good-prime first-layer formula. For example the normalized covariance numerators p³ Cov are +1 at 5, 0 at 7, −6 at 13, −2 at 17, and +4 at 43. I checked 15 primes by independent point counts for E and cubic-root pair counts.

## Why the higher digits do not change it, except at 11

By the [bad-prime quadratic recursion](https://github.com/eliottcassidy2000/math/blob/73009367a04724f1c134874e1b7b48984ad90085/05-knowledge/results/riemann_pollock_two_center_bad_prime_density_morse_recursion_20261211.md), the full density is constant on every smooth target residue class and its average on each class is the first-layer density. The two target positions could both lie in singular residue classes only if h is the difference of the two critical values ±w₀/9, with w₀²=1/3 (or zero, which h is not). The squared difference of that separation and 1/6 is

    4/243 − 1/36 = −11/972.

Thus the simultaneous singular residue is absent at all p≥5 except 11. On every residue class at least one density in the product is then constant, so the covariance is exactly the first-layer covariance.

At 11, the mod-11 cubic w³−w has root-count vector (3,1,1,0,0,2,2,0,0,1,1), with centered lag-one sum 1; the first-layer covariance is 11^(−3). There is exactly one simultaneous singular residue class, but the difference between its two lifted critical targets and h has valuation one by the displayed identity (the sum of the two separations is a unit). For two unit centers each singular correction is supported on the critical class modulo 11², so the two corrections have disjoint supports even inside that shared mod-11 residue. Each correction has conditional mean 11^(−2), since it replaces the one singular solution removed from the mod-11 count. The product conditional mean therefore loses exactly 11^(−4) on one residue of measure 1/11. This gives the asserted −11^(−5) correction and finishes the full-density calculation.

The arithmetic object retained by a joint local read is the twisted level-11 Frobenius trace, beyond the one-target root permutation count. No Hodge filtration or global glue is recovered from this trace alone.
