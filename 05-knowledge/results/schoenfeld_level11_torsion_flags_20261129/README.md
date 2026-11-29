# Schoenfeld's 8π, the level-11 fibre, and marked torsion

2026-11-29. Builds on [Schoenfeld, Bott and the gamma connection](../chanpak_log_gap_bott_permanent_20261124/README.md), [the three torsion-labeled classes and ten flags](../chanpak_shared29_midpoint_20261129/ARITHMETIC.md), [the Pythagorean 8-torsion certificate](../torsion_thresholds_square_sum_20261129/README.md), and [the two nines' identical path-cover profiles](../torsion_24_prime_graphs_20261129/NINES.md).

## 1. What really produces 1/(8π)

The [1976 Schoenfeld paper](https://www.ams.org/journals/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf), Theorem 10 and Corollary 1, gives the stated inequality **assuming the Riemann hypothesis**. Its factors can be traced in §6, not inferred from other occurrences of 8.

The positive zero density has leading term (1/(2π)) log(T/(2π)); it comes from the phase of the archimedean gamma factor in the zeta functional equation. Partial summation of the reciprocal height gives a factor 1/2 from integrating log(t)/t. Counting both conjugate zeros restores a factor of 2. Thus the summed absolute reciprocal weight through T scales like (log T)²/(2π). In the actual proof, the short smoothing scale is δ=log(x)/(π√x) and the transition height T₁ is asymptotic to 2π√x/log(x). In (6.9) the squared logarithm of T₁ turns 1/(2π) into 1/(8π), because its leading logarithm is half log(x). This explains the coefficient from the proof, not an assertion of asymptotic sharpness for the prime error. The rigorous bounds also control the smoothing tail and lower-order terms. In passing from θ to π by partial summation, the boundary log² loses one log, and the stronger (log x−2) form absorbs the integral's leading two. The small range, including 2657, comes from numerical checking. For that boundary, 2657 is prime, π(2657−)=383 and π(2657)=384, while li(2657)≈399.5968 and the error allowance is ≈16.1717: the jump puts the error within the bound.

There is a literal common Gaussian normalization with the earlier ball volume. If V(s)=π^(s/2)/Γ(1+s/2), the analytic extension of the unit-ball volume formula, then
    π^(−s/2) Γ(s/2) = 2/(s V(s)).
This is an exact identity for the zeta gamma factor by Gamma's recurrence. Both come from the Gaussian integral and its Mellin transform. The weight-two level-11 form uses q=exp(2πiz); termwise Mellin integration gives Γ(s)/(2π)^s and conductor completion adds 11^(s/2). This is a real shared analytic normalization, not an identification of the two L-functions. The 8 in Bott periodicity is a genuine period, not the squared half-log in (6.9), and level 11 does not enter the derivation of Schoenfeld's constant.

## 2. Level 11: one whole newform, three marked groups, exactly two probes

Modular curves tell us what the mark means: Y₁(N) asks for an actual rational point of exact order N, while Y₀(N) asks for a rational cyclic subgroup, not necessarily pointwise rational. Full rational torsion is a Galois-fixed subgroup of E over the algebraic closure. [Mazur](https://www.numdam.org/item/PMIHES_1977__47__33_0.pdf) allows exactly C₁,…,C₁₀,C₁₂ and C₂×C₂m for m=1,2,3,4 over Q. There is no rational order-11 point. The level 11 of a modular form is instead a conductor, and the same newform is attached to all rationally isogenous elliptic curves.

The [LMFDB level-11 fibre](https://www.lmfdb.org/EllipticCurve/Q/11/a/) is an explicit application. In LMFDB numbering (not Cremona numbering), 11.a1, 11.a2, 11.a3 have rational torsion 1,C₅,C₅ and share the entire newform f=η(z)²η(11z)². Neighboring curves are 5-isogenous. Their good local point totals agree, but their actual reduction groups need not. The replay completes the square and uses the elementary chord-tangent law to get:

| Prime | Common number of points | Number killed by 5 on 11.a1, 11.a2, 11.a3 |
|---|---:|---|
| 31 | 25 | 5,25,5 |
| 41 | 50 | 5,25,5 |
| 61 | 50 | 25,25,5 |

Thus at 31 the groups are cyclic 25, elementary abelian of order 25, cyclic 25. At 61 they are C₂×C₅², C₂×C₅², C₅₀. One marked probe never distinguishes all three: the common local point count is divisible by 5 (reduce a rational order-five point on 11.a2 for p≠5,11; check p=5 directly), and at a good prime the killed-by-5 cardinality is 5 or 25, with only 5 at p=5. Full rank two is only possible for p≡1 mod 5 by the Weil pairing. The only good such primes below 61 are 31 and 41, whose split is the same. Hence **31 and 61 give a smallest possible two-prime probe set**, both in number of primes and in largest prime. The signatures are (5,25), (25,25), (5,5). No amount of unmarked point totals or newform coefficients separates these three curves. This is an exact elliptic analogue of the two nine-classes agreeing on their whole unmarked path-cover profile while a marked port distinguishes them. It does not equate an exponent with a prime of reduction, or identify an isogeny with a tournament arc.

The torsion gives the familiar Eisenstein congruence a_p≡1+p mod 5 at good primes; at p=5 it also follows from the finite count, and p=11 has a₁₁=1 instead. There is a second, independent role for 11 and 24:
    f=q prod(1−q^n)^2(1−q^(11n))^2 ≡ q prod(1−q^n)^24=Δ (mod 11).
This follows coefficientwise from (1−X)^11≡1−X^11, without comparing the characteristic-zero weights 2 and 12. Here 24 is a genuine exponent from the eta product, not a torsion order in Mazur's list. The [calculation of the level-11 newform and its mod-five congruence](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf) is classical.

## 3. A real group on the triangle witnesses, and the three equal-order torsion collisions

Among the fifteen Mazur types exactly three orders repeat: 4, 8, and 12. In each pair the cyclic type has one nonzero rational 2-point; the product type has three. This is not just a classification of group orders: at **each** of the three orders there exist rationally isogenous curves with the same whole newform and those different group types.

* Order 4: y²=x³−x and y²=x³+4x are 2-isogenous at (0,0). The first has full rational 2 and on the second (2,4) doubles to (0,0). The good point totals at 3,5 are 4,8, forcing exact torsion order 4.
* Order 8: the earlier Pythagorean edge 9–16 gives y²=x(x+9)(x−16) with C₂×C₄. Quotient by (0,0), obtaining y²=x(x²+14x+625), using the standard quotient x³+a x²+b x → x³−2a x²+(a²−4b)x. The point (5,60) doubles to a point of x=25 and quadruples to (0,0); it has exact order 8. Good totals 8,16 at 7,11 bound the rational torsion by 8. This gives the two types from one specific square-sum edge, not just two abstract examples.
* Order 12: [90.c3 and 90.c7](https://www.lmfdb.org/EllipticCurve/Q/90/c/) are 2-isogenous and have C₂×C₆ and C₁₂, respectively. They are part of the [classified isogeny-torsion graphs](https://doi.org/10.1112/tlm3.12024).

The earlier three literal blue lines at orders 3 and 4 can model the **action** of the two-torsion group on a mark, not just match its cardinality. A mark is an endpoint board together with one of its directed triangles, counted separately at the two ends of a loop. Use the downward Hamilton frame and bit order (4,1),(3,1),(4,2) on four sites.

1. On the triple line 0↔1 there is just one mark.
2. On the quadruple line 0↔7 the two marks belong to board 7. Reflecting the vertices and reversing direction interchanges the two triangles. Its action is regular of order two.
3. On the quadruple loop 1↔6 there are two marks at either endpoint. Reflection interchanges the triangles within each endpoint. The unique isomorphism from board 1 to board 6 is the permutation (2,0,3,1) in zero-based image notation. It pairs the marks across ends; use its inverse in the other direction. This second involution commutes with the first because it transports a swap on a two-element set to the swap on the other set. They generate a regular Klein-four action on the four marks.

These are torsors, so there is no distinguished zero until a mark is selected. They model E(Q)[2] in the three possible ranks 0,1,2. In particular **each equal-order isogeny pair above lands in the two-mark vs four-mark blue actions**, even though its newform and total rational torsion order are identical. This strengthens the earlier numerical matching |T[2]| to explicit permutation actions. It is not a classification of curves or tournament classes by subgroup structure. It also does not turn the historical PPVW thresholds into torsion counts, rank bounds, or Chan–Pak exclusions. The moduli problem, the retained marks and the permitted operations specify exactly what is shared.

Run python3 replay.py for the local group probes, rational doubling and good-reduction counts, triangle actions, and initial coefficients of the eta congruence.
