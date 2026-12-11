# An irregular shear bank can switch integer frames before determinant two

**PROVED (unimodular onset).** Let \(\tau_D\) be \(\sqrt D\) times the least diamond budget at which all marked shears admit distinct primitive pencils in one unimodular lattice. Then
\[
\begin{array}{c|c}
\text{offsets}&\tau_D\\ \hline
0,D,2D+1,3D & 11/8-1/(8D)+O(D^{-2})\\
0,D,2D,4D+8 & 13/(4\sqrt6)+O(D^{-1}).
\end{array}
\]
For the first row an exact radical is given below. For the second row the limit is about \(1.326807<\sqrt2\), even though the arithmetic frame would require \(1+8/18>\sqrt2\). Restricting to an arithmetic frame can therefore fail *before* the anchor determinant reaches two. The distinction is not present in [Hadamard's consecutive-address theorem](hadamard_irregular_shear_bank_exact_quadratic_defect_20261211.md).

## Integer frame selector

Use \(D^{-1/2}\) units for both coordinates. At address \(q\), the offset is \(qD+e_q\), with fixed integer \(q,e_q\) and \(e_0=e_1=0\). Write \(v_q=(x_q,p_q-(qD+e_q)x_q)\), with \(x_q\ge0\) and width \(x_q+|p_q|\le B\). Physical determinants are determinants of these vectors divided by \(D\). Fix \(B\le B_0<\sqrt2\). The anchor physical determinant is \(-x_0x_1+O(D^{-1})\), hence \(-1\) for large \(D\) by distinctness. Thus the anchors are a basis. Write \(v_q=m_qv_0+n_qv_1\); by the other determinants both coefficients are bounded integers. On any limiting subsequence \(x_0\to a,x_1\to b\), one has \(ab=1\) and
\[
 q m_q a+(q-1)n_q b=0,\qquad
 A_q=\lim x_q=m_q a+n_q b .
\]
For \(q>1\), put \(m_q=-M,\ n_q=N\) with \(M,N>0\); then \(N/M=q(a/b)/(q-1)\), and primitivity requires the reduced pair. In particular \(|m_q|\le(q-1)B_0^2+o(1)\) and \(|n_q|\le qB_0^2+o(1)\). Both banks contain \(q=2\); this implies \(M=1\) there and \(N\in\{1,2,3\}\). \(N=1\) would give \(b=\sqrt2\), excluded. Thus only ratios \(a/b=1,3/2\) survive. At \(q=3\) the \(3/2\) ratio would require \((M,N)=(4,9)\), contradicting \(M<4\). At \(q=4\) it instead requires \((M,N)=(1,2)\), which is permitted.

More generally, for any fixed bank containing \(0,1\) and at least one other address, this argument leaves finitely many ratios below a fixed cutoff \(B_0<\sqrt2\). Each ratio comes with one primitive coordinate pair per address, or is ruled out. The finite-\(D\) deviations are \(x_0=a+O(D^{-1}),x_1=b+O(D^{-1})\): the first exact bounded ordinate away from the anchors pins the ratio to \(O(D^{-1})\), and the anchor determinant pins the product. For a surviving frame define \(z=D(x_1-(b/a)x_0)\). The limiting ordinates are
\[
 p_q=m_qp_0+n_qp_1+(q-1)n_q z+e_q A_q .
\]
Minimizing \(\max_q(A_q+|p_q|)\) is now a three-variable linear program for each frame. Conversely, to lift any fixed choice of \(p_0,p_1,z\), start with \(x_0=a,x_1=b+z/D\), and scale both anchor vectors by the positive factor making the physical determinant \(-1\). This factor is \(1+O(D^{-1})\). All reduced coefficient pairs give primitive rays, and the distinct addresses give distinct lines (their slopes have different leading terms). This proves the finite-frame optimization wherever its answer falls strictly below \(\sqrt2\). Near these budgets each chart has only one candidate line, since two vectors in its diamond have physical determinant bounded by \(B^2/D<1\).

## A missing address exposes a second frame

For \(q=(0,1,2,4)\) and \(e=(0,0,0,8)\), the arithmetic frame uses \((m_q,n_q)=(1-q,q)\). Its residual norm is \(8/18\), using the annihilator \((-3,8,-6,1)\) of the three quadratic columns, with equality by taking alternating saturated residuals. This frame is impossible below \(\sqrt2\).

In the other frame let \(b=\sqrt{2/3}, a=3b/2\). Horizontal costs are \((a,b,a,b/2)\); the \(q=2,4\) coefficient pairs are \((-1,3),(-1,2)\). Then \(p_4=p_0-4p_1+2p_2+4b\). The minimum possible right side at budget \(B\) is attained at \(p_0=p_2=a-B,\ p_1=B-b\). Requiring this minimum to be at most \(B-b/2\) gives \(8B\ge 3a+(17/2)b=13b\). At equality the horizontal costs are all smaller than \(B\); the displayed endpoint choices and the unique \(z\) that gives \(p_2\) attain equality. This proves the stated constant.

This is a marked lattice invariant, not an unlabelled tournament read or a finite-prime law. The group-theoretic sidecar is the primitive coordinate frame in \(\mathrm{SL}_2(\mathbb Z)\) (with anchor orientation reversed); the real quadratic residual alone forgets which frame was selected. The example shows why the discarded integral data matters.

## An exact radical for the consecutive incompatible bank

For \(q=(0,1,2,3)\) and \(e=(0,0,1,0)\), only the arithmetic frame survives below \(\sqrt2\). Set \(x_q=a+qh\), and denote ordinates by \(p_q\). Its exact equations are
\[
 p_q=(1-q)p_0+q p_1+Dq(q-1)h+e_q x_q,\qquad
 a(a+h)+((a+h)p_0-a p_1)/D=1.
\]
The third difference is \(-3x_2\). At the leading optimum \(B=11/8\), the four ordinate signs must be \(+,-,+,-\) and absolute values \(3/8\), by equality in the weighted triangle inequality with weights \((1,3,3,1)\). The limiting \(Dh\) is \(1/4\). In particular all signs remain strict near an optimal finite-\(D\) candidate.

Put \(k=1/(4D-6)\) and \(\beta=1+\frac32Dk\). Imposing equality at all four widths gives
\[
 h=ka,\quad B=\beta a,\quad p_0=B-a,\quad p_1=a+h-B,\qquad
 \tau_D=\frac{\beta}{\sqrt{1+k+D^{-1}[\beta(2+k)-2(1+k)]}}
\]
for all sufficiently large \(D\). Indeed the \(q=3\) equality gives \(B=a+\frac32Dh\), while the weighted sum of the four widths is \(11a+18h\). The determinant equation gives the radical and its expansion is the first row of the result.

For optimality rather than just a construction, take variables \(a,Dh,p_0,p_1\), and introduce nonnegative slacks \(s_q\) in the four signed widths \(x_q+\sigma_q p_q=B-s_q\), where \(\sigma=(+,-,+,-)\). This linear system is nonsingular for large \(D\): at \(1/D=0\), its weighted sum determines \(a=(8B-\sum w_q s_q)/11\), and the first three equations recover \(p_0,p_1,Dh\). Its inverse varies smoothly in \(1/D\). At the limiting optimum, the determinant function on these solved variables is \(a^2\) and has strictly negative partial derivative in each slack and strictly positive derivative in \(B\). The same signs persist locally for large \(D\). Any candidate no worse than the radical is in this neighborhood: the frame selector gives bounded limits, and the leading minimax bound forces equality, hence the unique signed ordinates and \(Dh\) just computed. Thus at fixed budget, positive slack would strictly lower the determinant, and lowering the budget below the all-active solution would also lower it. Neither can leave determinant one. This proves exact optimality.

## Consequence for discrete sampling

There is an additional arithmetic restriction in the same incompatible consecutive bank. Consider actual lattices \(\{(u,v)\in\mathbb Z^2:v\equiv mu\bmod n\}/\sqrt n\) and suppose their normalized budgets tend to \(11/8\) as \(D\to\infty\). Then the proof forces \(Dh\to1/4\). But \(Dh=(D^{3/2}/\sqrt n)\Delta u\), where \(\Delta u\) is an integer difference between the two anchor horizontal coordinates. Consequently if \(n/D^3\to c\) with \(0<c<\infty\), asymptotic attainment requires \(c=16\ell^2\) for some positive integer \(\ell\). The case \(c=0\) is impossible too. This is the quantized step mechanism of [Riemann's finite equal-gap penalty](riemann_collective_shear_onset_integer_bank_square_penalty_20261211.md) applied to a nonzero optimal slope: the finite lattice must now hit a particular nonzero mesh point, not merely avoid zero. These are necessary conditions only, not an existence statement for any allowed \(c\) or for prime moduli. In the compatible case with nonzero quadratic residual coefficient \(\lambda\), the corresponding sharp-limit target is \(Dh=-\lambda\) rather than \(1/4\); the same mesh test applies to any sequence with \(B\to1\).

## Replay

Run the following with Node. It checks the all-active radical and determinant, as well as the alternate-frame construction and its asymptotic constant, at six values of \(D\). The preceding proofs, not these floating checks, establish the optima.

```js
const A=Math.sqrt(3/2), b=1/A, T=13*b/8;
if(!(A<T&&T<Math.sqrt(2)&&1+8/18>Math.sqrt(2)))throw Error();
const p0=A-T,p1=T-b,d=(A-T+p0-3*p1)/3;
const w=[A+Math.abs(p0),b+Math.abs(p1),A+Math.abs(-p0+3*p1+3*d),b/2+Math.abs(-p0+2*p1+6*d+4*b)];
if(w.some(x=>Math.abs(x-T)>1e-12)) throw Error(w);
for(const D of [100,300,1000,3000,10000,30000]) {
  const eps=1/D,k=1/(4*D-6), B0=1+1.5*D*k;
  const a=1/Math.sqrt(1+k+eps*(B0*(2+k)-2*(1+k))),h=a*k,t=a*B0;
  const xs=[a,a+h,a+2*h,a+3*h], s=t-a,u=a+h-t;
  const ys=[s,u,-s+2*u+2*D*h+xs[2],-2*s+3*u+6*D*h];
  if(xs.some((x,i)=>Math.abs(x+Math.abs(ys[i])-t)>1e-12)) throw Error('active');
  if(Math.abs((a*(a+h)+eps*((a+h)*s-a*u))-1)>1e-12)throw Error('det');
  if(Math.abs(D*(t-11/8)+1/8)*D>1)throw Error('expansion');
  // Nonconsecutive frame and e4=8. Scale to determinant minus one.
  const a0=A,b0=b+d/D;
  const scale=1/Math.sqrt(a0*b0+(b0*p0-a0*p1)/D);
  const x=[a0,b0,-a0+3*b0,-a0+2*b0];
  const y=[p0,p1,-p0+3*p1+2*D*(-a0)+3*D*b0,-p0+2*p1+4*D*(-a0)+6*D*b0+8*x[3]];
  if(x.some((v,i)=>Math.abs(scale*(v+Math.abs(y[i]))-T)*D>100))throw Error('alternate frame');
}
console.log({nonconsecutive:T,consecutive:11/8,checkedD:6});
```
