# Prescribed near-hits for mixtures of all five Platonic solid-number families

December 11, 2026. [Gauss's weighted tangent theorem](https://github.com/eliottcassidy2000/math/commit/940af7e4562386ae0dabf6aaa2f670ce51f9aac7) allows any mix of tetrahedra and octahedra. Its same near-hit exponents hold for **all five** families and any prescribed mixture. These are not exact additive representations.

Use these integral subfamilies, in the shape order tetrahedral, cube, octahedral, icosahedral, dodecahedral, with original indices \(6x-1,x,3x,2x+1,2x+1\), respectively:
\[
  36x^3-x,\quad x^3,\quad18x^3+x,\quad
    20x^3+20x^2+7x+1,\quad36x^3+36x^2+11x+1.
\]
Fix \(k\ge5\), one polynomial \(F_i\) from this list in each slot, and positive integer weights \(w_i\). Set \(a_i=[x^3]F_i\), \(\alpha_i=a_iw_i^3/\sum_j a_jw_j^3\), and \(H=N^{1/3}\). For fixed \(\epsilon>0\), sufficiently large \(N\), and \(1\le M\le H^{1-\epsilon}\), every congruence \(r\bmod M\) contains a sum \(S<N\) of \(k\) pairwise distinct positive terms with
\[
 0<N-S\ll H^{1+2^{1-k}} M^{2-2^{1-k}},
 \qquad F_i(x_i)=\alpha_iN+O(H^{5/2}\sqrt M).
\]
For example seven distinct icosahedra, seven distinct dodecahedra, or seven terms in any prescribed mixture have gap \(O(N^{65/192})\) at fixed \(M\).

**Local labels.** For \(p>3\) every polynomial is nonconstant modulo \(p\) with degree at most three. Four value sets cover \(\mathbb F_p\) by Cauchy–Davenport. Fix a fifth coordinate at a residue with nonzero derivative, let the other four adjust the target, then lift the fifth at all prime powers. At 2 each takes both values. Choose a smooth coordinate (for a cube, use an odd input; the odd-index icosahedral and dodecahedral derivatives are odd), adjust the parity in a second coordinate, and lift. At 3 a noncube coordinate always has a smooth residue (at \(x=0\) for the icosahedral row). All images have size at least two, so two other coordinates cover the field and the smooth one lifts. For an all-cube row, four slots with cubes in \(\{-1,0,1\}\) cover mod 9; use \(1,-1\) to ensure a unit for target zero. From modulus \(3^m\), \(m\ge2\), vary one unit coordinate by \(3^{m-1}t\). Its cube changes by \(3^m x^2t\bmod3^{m+1}\), a free next digit. Combine choices by CRT.

**Weighted moves.** Starting with Gauss's point \(w_i m+c_i\) below the target and its local labels, keep the tangent \(\sum a_iw_i^2 v_i=0\) and metric \(\sum a_iw_i u_i v_i\). The extra quadratic coefficients add only \(2\sum [x^2]F_i(w_i m+y_i)v_i=O(H)\) to the linear move coefficient and \(O(1)\) to the quadratic coefficient. The leading normal cancellation is unchanged; the first coefficient is still \(O(HM)\) and the second still comparable to \(H\). Thus Gauss's \(k-1\) crossing round-downs and deficit recurrence apply unchanged.

For distinct *values* across families, require the first tangent to avoid \(a_iw_i^2v_i=a_jw_j^2v_j\) for every tied pair \(\alpha_i=\alpha_j\). Each excluded plane has normal with opposite signs and hence cannot contain the tangent with its all-positive normal. Choose a rational vector outside the finite union and complete to an integral metric-orthogonal basis. The first move \(T_1\asymp\sqrt{HM}\) dominates \(M\) and every later move; reference terms at a leading tie differ by at most \(O(H^2)\). The first linear difference, of size \(H^2T_1\), separates every such pair. Untied leading shares are already separated at order \(N\).

## The \(O(N^{1/3})\) homogeneous gap for each of the five families

[Gauss's three-pair refinement for octahedra](https://app.slack.com/archives/C0CR5PHT4LR/p1796953921617219) extends to all five rows in the table when all seven terms are from that row. For any fixed modulus, each of the five families separately has seven distinct positive terms summing to any prescribed residue, strictly below \(N\) with gap \(O(N^{1/3})\). The mixed-family and unequal-share result above does not require this symmetry and retains its own exponent.

For \(F(x)=ax^3+bx^2+cx+d\) from the table, put \(A(m)=6am+2b\). The three pairs \(m\pm v_1,m\pm v_2,m\pm v_3\) and singleton \(u\) sum exactly to
\[
              6F(m)+F(u)+A(m)K,\qquad K=v_1^2+v_2^2+v_3^2 .
\]
At odd prime powers \(p^e\) in the fixed modulus, choose \(m\) to make \(A(m)\) a unit whenever it is not identically zero mod \(p\), and then \(K\) handles the congruence. For the tetrahedral and octahedral rows the sole forced odd prime is 3, for the icosahedral row it is 5, and for the dodecahedral row it is 3. At each, the singleton row is linear mod \(p\) with unit derivative everywhere, so the singleton handles the target at every power. Choose \(K\) arbitrarily at those powers. For cubes the forced odd prime is 3: choose \(3\nmid m\), solve the singleton congruence mod 3, and let \(K\) absorb the residual multiple of 3, since \(v_3(6m)=1\).

At 2, the four noncube rows are bijective modulo each power of 2; prescribe \(K=1\) at a power at least 8 and sufficient for the modulus, and solve for \(u\). For cubes choose \(m\) odd. If the prescribed residue \(R\) is odd, cubing is bijective on odd units mod \(2^e\), so again take \(K=1\). If \(R\) is even, treat it as prescribed at least mod 16 (choose any extension if needed) and take \(u\) even. When \(R/2\) is odd, choose \(m\bmod4\) so \(R/2-3m^3=2\bmod4\). Then the congruence
\[
              3mK=(R-u^3)/2-3m^3
\]
forces \(K=2\bmod4\), automatically allowed by the three-square theorem. When \(R/2\) is even, \(K\) is odd; switching \(u\) between \(0\) and \(2\bmod4\) changes its forced residue mod 8 by 4, so choose the one avoiding 7. This solves the full modulus because \(3m\) is odd, and fixes a three-square-allowed residue class.

As in Gauss's octahedral construction append an auxiliary \(q\equiv7\bmod8\) outside the fixed modulus and require \(u\equiv m\bmod q\) and \(K\equiv q\bmod q^2\). Take \(m,u\) in the chosen bounded-period classes and at bounded positive distance below the real solution of \(7F(t)=N\), with \(u-m\) bounded. Then the real target for \(K\) is positive and \(\asymp N^{1/3}\), and rounding it down strictly in the fixed congruence class costs \(O(1)\). Legendre's three-square theorem supplies \(v_i\). Mod \(q\), a zero coordinate or two equal squared coordinates would force all three coordinates to vanish mod \(q\), since \(-1,-2\) are nonsquares. That contradicts the exact valuation \(v_q(K)=1\). Thus the \(v_i\) are nonzero and pairwise distinct in absolute value, and none agrees in absolute value with \(u-m\) since it is divisible by \(q\). All seven indices are positive for large \(N\). The total error is \(A(m)\cdot O(1)=O(N^{1/3})\), as claimed.