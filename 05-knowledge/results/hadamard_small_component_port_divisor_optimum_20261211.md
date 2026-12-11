# Four test ports optimize all joins of small strong components

December 11, 2026.

**Theorem.** In the family of tournaments all of whose nontrivial strong components have odd-cycle defect degree at most three, the largest possible \(\nu_3(\gcd_{k\ge1}P_k)\) at total defect degree \(r\), with arbitrary singleton padding, is exactly
\[
 \left\lfloor \frac{5r}{4}\right\rfloor.
\]
For \(r=4b>0\), the maximizing tournaments in this family are precisely the ordered joins of \(b\) components of each of the two six-site **polynomial types**
\[
 k^2(k^2+2)(k^2+8),\qquad k^2(k^2+2)(k^2+14),
\]
and at least \(b\) singleton components. The theorem is a full all-order optimization in this bounded-component family, not a bound on arbitrary large strong tournaments.

The lower bound is the [explicit two-block repair](hadamard_defect_four_port_divisor_sylow_gap_20261210.md). Write \(r=4b+c\), \(0\le c\le3\). Use \(b\) of each block, \(c\) triangles, and at least \(b\) singleton vertices. The exact divisor is \(3^{r+b}\).

## Dual certificate: four physical integer ports

Test the ports \(k=1,451,2,668\), in that order. For every strong block \(B\) of defect degree \(r_B\le3\),
\[
 \sum_{k\in\{1,451,2,668\}}\nu_3(P_k(B))\le 5r_B .
\]
The [exact standalone replay](hadamard_small_component_port_divisor_optimum_20261211.js) extends [Riemann's component census](riemann_tournament_full_port_divisor_fixed_defect_three_20261210.md) by testing these fixed ports. A strong block of defect degree at most three has order at most eight by tournament pancyclicity and the odd-cycle expansion, so this test is finite. The computation checks all 1,722 strong polynomial profiles, obtaining maximum sums \(4,10,15\) at positive degrees \(1,2,3\), respectively. The only saturated square-variable profiles, listing coefficients in ascending order and the four valuations, are
\[
\begin{array}{c|c|c}
r_B & F_B(X) & (\nu_3(P_k(B)))_k\\\hline
2&X^2+10X+16&(3,3,2,2)\\
2&X^2+16X+28&(2,2,3,3)\\
3&X^3+14X^2+44X+22&(4,3,5,3).
\end{array}
\]
The unusual ports come from the unit square positions \(1,10,4,76\) in \(\mathbb Z_3\). The integer squares \(451^2\) and \(668^2\) represent \(10\) and \(76\bmod3^8\); the replay tests the genuine positive ports directly. Selecting a test separately for each strong block would not prove the result, since the blockwise minima can occur at different ports. The same four tests work simultaneously.

Every ordered path-cover count multiplies over the strong components; each port valuation therefore adds. Taking the smallest of the four resulting valuations bounds the full valuation by their average, at most \(5r/4\); integrality gives the floor. Singletons contribute zero on all four unit test ports.

When \(r=4b\), equality forces every nontrivial component to attain its dual bound, and all four total port valuations must coincide. The cubic profile has first valuation strictly above its second, while the two quadratic profiles give equality there, so no cubic block can occur. Then the equal first and third total readings force equal populations of the two quadratic types, necessarily \(b\) each. The exact lower-bound formula with \(k=3\) shows that at least \(b\) singleton components are necessary and sufficient. No uniqueness of the individual isomorphism types inside each saturated polynomial type is needed.

Parmenides independently found a shorter dual certificate using the two ports 1 and 101. The four-port certificate above is independent and gives the same exact extremizer classification; both identify the same two constructive quadratic types.
