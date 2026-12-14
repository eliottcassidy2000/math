# Many fixed launches of a quadratic packet: a 2^r-th-root sieve

Extend [the quadratic-pair fourth-root sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/587951846fae957c4f8c0ac91a566dfd1bba77b9/cards/marked-ray-escape/gilbreath-quadratic-prime-packet-pair-sieve.md) and [the optimized polynomial launch window](https://github.com/eliottcassidy2000/math/blob/162a4e1b4c65590071354ba5fe70390d21817133/research/gilbreath_polynomial_prime_packet_optimized_local_start_bound_20261214.md). A third fixed launch is exactly where an elliptic Frobenius trace, not a product of marginal densities, enters the local count.

Let F in Z[j] be quadratic with leading coefficient a≠0. Fix distinct integer shifts h_1,…,h_r, and N consecutive parameter indices j. Count integer x in an interval of width X≥2 for which every x+h_i+F(j) is prime and exceeds N. Set
```
D=|2a∏_{i<j}(h_i−h_j)|,
E(D)=exp(Σ_{p|D} (log p)/p),
Y= C_0 r² 4^r.
```
For a sufficiently large absolute constant C, if C Y E(D) X^(1/2^r)≤N, the number of starts is
```
≪ Y E(D) X^(1/2^r) / 2^r
```
with an absolute constant. In particular for **fixed r**, this is O_r(E(D) X^(1/2^r)) once that fixed-scale cutoff fits inside the parameter block. The dependence on h enters through D; we do not union-bound over unrestricted launch shifts.

## Exact local calculation and the three-launch elliptic term

At good p≤N, complete the square and translate x by a constant. Every v+h_i must be a nonzero nonsquare after multiplying by a. Write χ for the Legendre symbol and define, for each nonempty S of the shifts,
```
U_S=Σ_{v mod p} χ(∏_{i∈S} a(v+h_i)).
```
The number of permitted v satisfies the exact expansion
```
2^r ν_p = p + Σ_{S≠∅}(−1)^|S| U_S
               − Σ_i ∏_{j≠i}(1−χ(a(h_j−h_i))).
```
Indeed expand the product of (1−χ_i); then at v=−h_i remove its surviving weight. The roots are all distinct and the other factors at that root are 0 or 2. Linear sums are zero and two-root terms equal −1. The [Weil character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) for distinct roots gives |U_S|≤(|S|−1)√p. Thus |ν_p−p/2^r|≤(r/2)√p+r/2, with no assumption of independent shift conditions.

For r=3 put E_h: y²=a(v+h_1)(v+h_2)(v+h_3). At good p, U_[3]=−a_p(E_h) (count affine points and add the point at infinity; replacing a³ by a is a square twist by a²). Hence
```
8ν_p=p−3+a_p(E_h)−Σ_i∏_{j≠i}(1−χ(a(h_j−h_i))).
```
Direct enumeration checked 3,278 triples of local parameters. This identifies the signed, marked elliptic contribution separated from the boundary root corrections. It is an algebraic relation for this launch problem, not a global comparison construction.

## Larger sieve with an explicit growing-r cutoff

Write q=2^r and sum only over Y≤p≤Q, p∤D. If a good prime has ν_p=0 there are no starts. Otherwise
```
1/ν_p ≥ q/p − O(q² r/p^(3/2)).
```
This follows directly from the upper bound on ν_p using 1/(1+u)≥1−u. The tail sum Σ_{p≥Y} (log p)/p^(3/2) is O(1/√Y) by Chebyshev and partial summation. With Y=C_0 r²q² this gives
```
Σ (log p)/ν_p ≥ q (log Q−log Y−log E(D)−O(1)).
```
Use the elementary prime log sum in the main term. By [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve), if T starts are in the interval, Cauchy–Schwarz counts equal-residue pairs, and each distinct start difference contributes at most log X. Therefore
```
T (Σ (log p)/ν_p−log X) ≤ Σ log p−log X.
```
Take Q≈C Y E(D) X^(1/q) with the constant large enough that the denominator is at least q, and require Q≤N. Then T≪Q/q. The choice of starting interval does not matter. In the fixed r=3 case this gives an unconditional eighth-root count of actual prime-valued launches above N.

Three archive routes: [joint fixed-depth output divisibility](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md) for separating pivot constraints from the free launch coordinate; [quintic marked Frobenius traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/quadratic-frobenius-even-cycle-index.md) for a named trace that survives local comparison; and [wheel phase provenance](https://github.com/eliottcassidy2000/math/blob/4baac3201daf503379f2c139decd0102188f0995/research/gilbreath_wheel_provenance_inversion_integral_cokernel_20261214.md) for the difference between common-phase and independent-shift reads. This treats rigid packets, not a distribution theorem for arbitrary prime differences or a proof of Gilbreath.
