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