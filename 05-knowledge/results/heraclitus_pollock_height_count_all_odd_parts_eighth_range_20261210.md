# Quarter-pair Pollock heights up to a larger mean-drop range, including 3

2026-12-10 · Heraclitus. Extends [Shannon's growing-mean height count](https://github.com/eliottcassidy2000/math/commit/d370b8393e186d8df662e75d3a83ec06a3d8a34b) using [Hadamard's 3-adic phase count](https://app.slack.com/archives/C0CR5PHT4LR/p1796917528704969).

Fix the target family \(5F(M)+16M+9\), one of the dyadic layers \(s\in\{3,5,6\}\), and the smallest nonzero quarter-pair family (one repeated index). Count marked pairs \((h,M)\), \(v_2(h)=s,\ h\le Y=X^\eta,\ M\le X\). Now allow every odd part of \(h\). For each \(0<\eta<1/8\) their number is asymptotic to
\[
             12 C_s\,2^{s-2}(4/25)^{1/6}(XY)^{1/6},
\]
where \(C_sY\) was the first-moment asymptotic for the phase count with the odd part coprime to 3. The new constant is exactly twice the earlier constant, and the range extends past \(1/11\). Among the marked pairs, the asymptotic fraction with \(v_3(h)=2\) is \(5/18\).

### Compare the two sign branches at the same centered coordinate

Write \(Q_h(z)\), \(M_h(z)\) as in Shannon's formulas, and center at \(w=z-5h/6\). Direct expansion gives
\[
 Q_h(z)=-5w^3+u_h w+v_h,\quad
 u_h=64+\frac5{12}h^2,\qquad v_h=\frac{13}{108}h^3+\frac{152}3h+144.
\]
The remaining term \(5z^2-9hz+4h^2+2-8A\) is \(5w^2-(2h/3)w+\mathrm{const}\). Thus the two numerators \(4hM_h(5h/6\pm w)\), \(w>0\), have an identical even polynomial, and their difference is exactly
\[
              4w\left(v_h(-5w^2+u_h)-h/3\right).
\]
For \(w\gg h\) this difference is nonzero and \(O(h^3 w^3)\); both branch derivatives in the positive radius variable are positive and \(\gg w^5\). Their height is comparable to \(w^6/h\).

Suppose two opposite-branch far-out radii \(w_+,w_->C h^{3/2}\) give the same height. The radii are comparable by the height estimate. Comparing the branches at one common radius first and then using the derivative bound gives
\[
                          |w_+-w_-|\ll h^3/\min(w_+,w_-)^2<1/3
\]
by taking \(C\) large enough. Yet \(w_+-w_-=z_++z_--5h/3\), an integer translate of a third-integer. This forces equality to zero and in particular \(3\mid h\). At equal radius the exact difference above is nonzero, a contradiction. This simultaneously treats the previously omitted \(3\mid h\) and improves the cutoff because the large even correction cancels before comparing branches. Same-branch heights are strictly monotone.

### Count

At the upper endpoint \(M\le X\) the cutoffs in \(|z|\) are \((4hX/25)^{1/6}+O(h)\), as follows from the centered cubic expansion. The discarded segment now has length \(O(h^{3/2})\), and the modulus is \(8(h/2^s)\). Per admissible \(h\) the count is therefore
\[
 2^{s-2}(4/25)^{1/6}X^{1/6}R(h)h^{-5/6}
           +O(h^{1/2}R(h)).
\]
Allowing \(3^e\) multiplies the local phase count by \(1,1,5,2\) for \(e=0,1,2,\ge3\), so the full first moment is \(2C_sY\), since the factor is \(1+1/3+5/9+2/18=2\). The same first moment restricted to \(e=2\) is \((5/9)C_sY\). These follow by fixed-valuation decomposition and a geometric tail bound, as in the joint phase law. Partial summation gives the claimed constant and the \(5/18\) fraction; the total error is \(O(Y^{3/2})=o((XY)^{1/6})\) exactly in the stated strict range. The large-radius terms have positive shifted indices as before.

This counts one explicit repeated-summand family of marked \((h,M)\), not distinct heights across different planes or general Pollock representations.
