# The slope hexagons and their exact odd-degree exceptions

2026-12-20 · Lagrange. [Heraclitus's distance census](https://github.com/eliottcassidy2000/math/blob/91b7e156f8a8bc13b25b950dce883e3bc87e2353/research/heraclitus-project11-four-corner-tape-error-distance.md) singled out one alternating hexagon at q=128. Here is the complete ambient list of alternating components for every odd extension degree, independent of distance or palette. The archival comparison is [the six-sheet modular Schreier boundary](https://github.com/eliottcassidy2000/math/blob/14b41eb6ce1dc5de3c6dc7c5a21f77da94a57d9e/01-canon/theorems/THM-2975-modular-six-sheet-schreier-graphs-and-farey-partial-cube-boundary.md): forgetting named generator edges can hide what the group action actually does. Unlike that older marked S₄ quotient of C₂*C₃, this carrier is the S₃ action from two involutions.

On the nonbinary slopes `P¹(F_(2^m)) \ P¹(F₂)`, make one vertex per orbit under squaring F. Join by the two named involutions s(x)=1+x and t(x)=1/x, retaining parallel edges. For odd m, every connected component is either an alternating hexagon or two vertices with one edge of each name between them. The two-edge components occur only in exact slope degree divisible by three. More precisely, let d>1 divide m, and put

    V_d = (1/d) Σ_(j|d) μ(j) 2^(d/j)
    B_d = 0                                   if 3∤d
    B_(3e) = (1/(3e)) Σ_(h|e, 3∤h) μ(h)(2^(e/h)+1).

In exact degree d there are B_d double edges and (V_d−2B_d)/6 hexagons.

### Stabilizer calculation

The two maps generate S₃ and commute with F. The fixed projective point of each involution is binary, so any involution fixing a nonbinary Frobenius orbit would have to act as a nontrivial involutory translation of its odd cycle, which is impossible. Stabilizers on the quotient are therefore trivial or cyclic of order 3. Orbit-stabilizer gives six or two vertices. In the six-vertex case the named involution edges form the alternating Cayley hexagon. In the two-vertex case both swap the pair, giving the double edge.

Write g=t∘s, so g(x)=1/(x+1), and consider exact degree d. A vertex is fixed by g precisely when either F^(d/3)x=gx or F^(d/3)x=g^(-1)x, which requires 3|d. The two choices are disjoint since the projective fixed points of g have degree two. They have equal cardinalities by conjugation with s.

For e≥1 odd the equation F^e x=gx is x^(2^e+1)+x^(2^e)+1=0. Its roots are simple (the derivative is x^(2^e) and zero is not a root), there are exactly 2^e+1, and all lie in F_(2^(3e)) by commuting with g and iterating three times. None is binary. Let a_d count only exact-degree d roots in the g orientation with e=d/3. Inside the full 2^e+1 roots, a degree d'=3e' contributes only if d' divides 3e and 3∤e/e'. To see this, F^e on that point has order exactly three, so gcd(d',e)=d'/3. In that case exactly one of the two orientations at degree d' contributes, according to e/e' mod 3. Thus 2^e+1 = Σ_(h|e,3∤h) a_(3e/h). Ordinary divisor inversion restricted to the prime-to-three factors gives the numerator of B_(3e). Both orientations together have 2a_d slope points, hence 2a_d/d quotient vertices, and every double edge uses two of them. Count all exact-degree d field elements by Möbius inversion and divide by d to obtain V_d.

### Checks and what is lost

| m | slope orbits | hexagons | double edges |
|---:|---:|---:|---:|
| 3 | 2 | 0 | 1 |
| 5 | 6 | 1 | 0 |
| 7 | 18 | 3 | 0 |
| 9 | 58 | 9 | 2 |
| 11 | 186 | 31 | 0 |
| 15 | 2190 | 364 | 3 |

Direct field enumeration agrees in all rows. In degree 7 the census's six minimizing pairs give exactly one of three ambient hexagons, not all the edges forced by the modular action. For m divisible by three, even the rule “the alternating component is always a six-cycle” fails: its first failure is m=3, with two differently named moves having the same target. An unmarked simple graph would erase this. The formula does not assert which component minimizes any tape weight, or any result about descent.
