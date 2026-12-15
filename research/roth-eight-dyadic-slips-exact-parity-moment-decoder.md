# Exact eight-slip dyadic optimizer: a 32-adic table and parity recursion

[Euler's fourth-coefficient bound](https://github.com/eliottcassidy2000/math/blob/0996d51734bb2b9c48ddf8e5af9570aadd1928f5/research/roth-eight-dyadic-slips-fourth-coefficient-ceiling.md) gives the ceiling \(4e+3\) but leaves the earlier moments with general fixed deeper slips. Here is an exact finite decision procedure, using one fixed table independent of e and k. The fourth ceiling is not always attainable: the fixed deeper tape \((-4,2,2)\) in normalized coordinates has optimum \(3e+4\), strictly below it at every e≥2. The scope is the balanced ordinary overlap, not the released terminal space.

## Reduction to three moments in rectangular precision

Use eight odd normalized entries \(1+2z_i\) and fixed deeper normalized entries \(2v_j\), after dividing the actual displacements by \(2^e\). Set \(S=\sum_jv_j\), and assume the previously open case \(S\equiv0\bmod4\), with the [third-coefficient bit](https://github.com/eliottcassidy2000/math/blob/8568c547f4f8d1d71e2de7df3e2638e3c691b457/research/roth-dyadic-four-shallow-slips-and-deep-moment-bits.md) equal to zero. Define
\[
 Z_0=-4-S,\qquad W_0=-2-Z_0-\sum v_j^2,\qquad
 U_0=-(8+6Z_0+12W_0)/8-\sum v_j^3 .
\]
Here \(U_0\) is integral and even. For target effective depth \(3e+3\le L\le4e+3\), write
\[
 A=L-e-1,\quad B=L-2e-2,\quad C=L-3e-3.
\]
Then the target is attainable **iff** the tuple z satisfies the three moment congruences
\[
(\textstyle\sum z_i,\sum z_i^2,\sum z_i^3)\equiv (Z_0,W_0,U_0)
\pmod{(2^A,2^B,2^C)} .
\]
Indeed the first three elementary coefficient thresholds are \(v_2(B_1)\ge L-e\), \(v_2(B_2)\ge L-2e-1\), \(v_2(B_3)\ge L-3e\). Newton allows replacement by the corresponding power sums with precision \(L-e,L-2e,L-3e\); mixed terms from already enforced lower moments vanish at each subsequent precision. Expanding the moments of \(1+2z_i\) gives factors 2,4,8, with the previously enforced errors again vanishing at the required precision. Euler's fourth slot is then at \(4e+3\), not lower. At slot five the coefficient is zero mod 4: its terms mod 4 are \(\binom85+2\binom74\sum z_i+2\binom84 S\), all multiples of four. For l≥6 the weight \(el+v_2(l)\) already reaches \(4e+3\). Thus no higher requirement was dropped. Fixed deeper tape and e give one finite integer solution for every k where that many factors are allowed, since the optimization and three required precisions do not involve k.

## Constant mixed-parity table and exact singular recursion

The table state is a triple modulo 32 and the occupancy mask of \(z_i\bmod4\). Start at the zero state; each of eight steps adds \((r,r^2,r^3)\) for \(0\le r<32\) and ORs in the bit \(r\bmod4\). The reproducible finite certificate below verifies exactly:

> The 7,168 triples admitting any mixed-parity representation modulo 32 all admit a representation with at least three residue classes modulo 4.

For each such representation choose three variables from distinct mod-4 classes. The determinant of the three moment derivatives is 6 times their Vandermonde; its 2-adic valuation is exactly two. Consequently every exact target triple with that residue modulo 32 lifts, holding the other five coordinates fixed. For clarity, the inverse derivative has denominators at worst 4; a residual divisible by \(2^s\), s≥5, produces a correction divisible by \(2^{s-2}\), and after the step the residual is divisible by \(2^{2s-4}\). Changes are divisible by 8 and preserve the determinant valuation. This is an exact 2-adic Newton argument, not an independent lift of the three rows. Truncating gives an integer at any finite precision.

To decide a rectangular request, check whether one of the table's 7,168 triples agrees with the requested bits up to 5 in each coordinate. Agreement suffices even when the requested exponents differ, because one can choose exact target coordinates separately with the required residue and requested low bits before applying the joint Newton step. If none agrees, any solution must have all \(z_i\) of the same parity (otherwise its mixed mod-32 representation would be in the table). Write \(z_i=2y_i+b,\ b=0,1\). For each permitted b, transform the required targets successively:
\[
 Z'=(Z-8b)/2,\qquad W'=(W-4bZ'-8b^2)/4,\qquad
 U'=(U-12b W'-6b^2 Z'-8b^3)/8 .
\]
The new precisions are \((A-1,\max(0,B-2),\max(0,C-3))\). Check divisibility of each numerator by the indicated denominator only to the precision actually required, discarding an empty row. The differences between precisions start at \(e+1\) and only increase along a nonempty recursion, so substituting previously determined moments is exact even after truncation. This recursion terminates at A=0. Sufficiency follows by reversing the literal parity substitution; necessity was the mod-32 replacement. Binary search in L gives the exact depth. Backtracking the fixed table gives a seed, followed by Newton and inverse parity substitutions if actual integer slips are wanted.

## An analytic strict obstruction below the fourth ceiling

Take \(v=(-2,1,1)\), hence \(S=0,(Z_0,W_0,U_0)=(-4,-4,14)\). To exceed \(3e+4\) one must have \(\sum z_i=0\bmod4,\ \sum z_i^2=4\bmod8,\ \sum z_i^3=2\bmod4\). This is impossible. The square condition makes the odd count a multiple of four. Eight odds would give square sum 0 mod 8. With zero odds the square condition forces an odd number of entries \(2\bmod4\), contradicting the linear condition. With four odds there must be an even number of such entries, so the cubic moment equals the linear moment mod 4, another contradiction. Conversely the two-coordinate repair sets the first two moments to their needed precision and the passing third bit gives depth at least \(3e+4\); slots four and above allow that depth for all e≥1. This proves the exact mixed-tape counterexample analytically. By contrast \(v=(4)\) attains the fourth ceiling for e=1 through 12 in the replay.

[Finite certificate and decoder](../experiments/roth-eight-dyadic-moment-decoder.js): verifies the full mixed-parity projection of all eight-entry states without generating \(32^8\) tapes, and replays 24 named depth claims. The fixed-table check is the computational part of the general theorem; the strict example has the short parity proof above. This gives effective local selection and no estimate on a common global marked witness.
