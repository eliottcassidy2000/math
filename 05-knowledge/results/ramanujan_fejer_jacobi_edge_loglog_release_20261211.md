# Fejér small tilts: the log-log retreat and the centered release window

**PROVED in the limiting cumulant.** [Shannon's detuned quarter turn](shannon_detuned_quarter_turn_fejer_jacobi_small_tilt_20261211.md) and [Kaczynski's Jacobi penalty](kaczynski_detuned_jacobi_exact_all_degree_penalty_20261211.md) give the leading small-tilt root-sum cap. The boundary is actually at a shorter effective length:
\[
 L=\log(1/\tau),\quad \tau e^\ell\ell^{m+1}=1,\qquad
 \ell=L-(m+1)\log L+o(1).
\]
All logs here are natural. The exact release root sum is \(s_m\ell+C_m+o(1)\), where \(s_m=m(m+2)/(2m+2)\) is the Jacobi root sum and \(C_m\) is given below. On the \(L\)-scale this supplies a \(-s_m(m+1)\log L\) correction and an explicit order-one centering. The original phase parameter is obtained by multiplying the root-sum cap by \(\pi/m\). These are iterated asymptotics after the large-conductor transfer, not a coupled \(u,\tau\) limit and not GRH.

## Boundary expansion for an arbitrary nearby profile

Use the limiting functional from the detuned bank,
\[
 J_\tau(P)=\int_0^\infty e^{-2r} f(\tau r e^r P(r))\,dr,
 \qquad f(z)=\log I_0(z).
\]
Write \(P(r)=\ell^m Q(r/\ell)\) with \(Q\) real monic. Let \(k=2m+3\) and define
\[
 {\cal B}(u)=\int_{\mathbb R}
   \left[e^{-2x}f(e^x u)-\tfrac14 u^2\,1_{\{x<0\}}\right]dx .
\]
The integral converges and, with the continuous value at zero, satisfies
\[
 {\cal B}(u)=u^2\left({\cal B}(1)-\tfrac14\log|u|\right)
\]
by shifting \(x\) by \(\log|u|\). Then uniformly over bounded coefficient families of \(Q\),
\[
 \frac{J_\tau(P)}{\tau^2\ell^k}
 =\frac14\int_0^1 s^2 Q(s)^2\,ds
  +\frac{{\cal B}(Q(1))}{\ell}+o(\ell^{-1}).
 \tag{1}
\]
This also holds for the first coefficient derivatives. Near the unrestricted monic Jacobi polynomial it holds for the second derivatives as well.

To see this, subtract the quadratic Taylor integrand only up to \(r=\ell\), and in the difference put \(r=\ell+x\). The argument of \(f\) is *exactly* \(e^x(1+x/\ell)Q(1+x/\ell)\). After factoring out \(\tau^2\ell^{k-1}\), the resulting integrand tends to the displayed boundary integral. For \(x<0\), the small-argument fourth-order Taylor remainder dominates uniformly by \(O(e^{2x})\) for \(x\) sufficiently negative; for \(x>0\), the linear upper bound dominates by \(e^{-x}\) times a fixed polynomial in \(1+x\). On bounded \(x\)-intervals convergence is uniform in the coefficients. First derivatives have the same domination by \(f'(z)=z/2+O(z^3)\) near zero and \(|f'|\le1\) globally.

For the second derivative claim, the unrestricted Jacobi polynomial has all its roots in \((0,1)\). Uniformly in a small coefficient neighborhood, \(|sQ(s)|\gg(1+s)^{m+1}\) for \(s\ge1\). Also \(f''(z)\ll z^{-2}\) for \(z\ge1\): \(f''\) is the tilted variance of \(\cos\phi\), bounded by the tilted second moment of \(1-\cos\phi\). The angular integral is comparable near zero to a Gaussian with scale \(z^{-1/2}\), giving a numerator \(O(e^z z^{-5/2})\) and denominator \(\gg e^z z^{-1/2}\); outside a fixed small arc it is exponentially smaller. Combining this positive-\(x\) estimate with the small-argument expansion \(f''(z)=1/2+O(z^2)\) on the negative side gives coefficient-Hessian domination. This is a local Hessian claim near the unrestricted optimizer, not at arbitrary polynomials with a root at the edge.

## Shift of the released root sum

Let \(J_j\) be monic orthogonal polynomials for \(s^2\,ds\) on \([0,1]\), \(h_j=\int_0^1 s^2J_j(s)^2ds\). The leading limit and the bounded-coefficient argument in the parent work imply the unconstrained rescaled optimum \(Q_\tau\) tends to \(J_m\). In the Jacobi basis the quadratic gradient in the coefficient of \(J_j\), \(j<m\), is \(h_j/2\) times that coefficient. Apply (1) to the stationary equations:
\[
 Q_\tau=J_m-\frac{2{\cal B}'(J_m(1))}{\ell}
                  \sum_{j<m}\frac{J_j(1)}{h_j}J_j+o(\ell^{-1}).
\]
Consequently the physical root-sum coefficient \(-[r^{m-1}]P\) of the unrestricted optimizer is
\[
 s_m\ell+C_m+o(1),\qquad
 C_m=2{\cal B}'(J_m(1))\frac{J_{m-1}(1)}{h_{m-1}} .
\]
No claim of uniqueness of a global crossover in tilt is required. For \(m=1\), \(J_1(1)=1/4\), and quadrature of the boundary profile gives \({\cal B}(1)\simeq0.46472971,\ C_1\simeq2.05890991\). Thus the single-root release is \(0.75L-1.5\log L+2.05890991\ldots+o(1)\).

## A finer cap penalty

Write \(J_{\tau,\mathrm{free}}\) for the unrestricted minimum and \(J_{\tau,\mathrm{cap}}\) for the minimum with root sum at most \(s_m\ell+\beta\), \(\beta\) fixed. Then
\[
 J_{\tau,\mathrm{cap}}-J_{\tau,\mathrm{free}}
 =\tau^2\ell^{2m+1}\left[
   \frac{h_{m-1}}4(C_m-\beta)_+^2+o(1)\right].
 \tag{2}
\]
Indeed the violation in the coefficient of \(J_{m-1}\) at the free point is \((C_m-\beta)_+/\ell+o(1/\ell)\). Correct only that coefficient to get an upper bound \(O(\ell^{-2})\) on the normalized penalty. The constrained minimizer converges to the same \(J_m\) by the leading least-squares limit. Local coercivity of the Hessian about the free minimizer then puts it within \(O(1/\ell)\) of that point. Taylor there, where the linear term is zero and the limiting Hessian in Jacobi coordinates is diagonal \(h_j/2\). The exact one-coordinate constraint is priced at \(h_{m-1}/4\) in Taylor's formula, while displacements in the other coordinates only add nonnegative cost. This proves (2), including equality at the centered cap.

More generally, if the cap is \(\sigma\ell+\beta\) with fixed \(\sigma,\beta\), put \(t=(s_m-\sigma)_+\) and \(Q_*=J_m+tJ_{m-1}\). The minimum has expansion
\[
 \frac{J_{\tau,\mathrm{cap}}}{\tau^2\ell^k}
 =\frac{h_m+t^2h_{m-1}}4+
 \frac{{\cal B}(Q_*(1))-\beta t h_{m-1}/2}{\ell}
 +o(\ell^{-1}).
\]
For this formula translate the feasible set by \(-(\beta/\ell)J_{m-1}\) to make it fixed, expand (1), and use uniqueness of the limiting projection. Uniform first correction on bounded sets and convergence to the unique minimizer are sufficient for the value expansion. Formula (2) resolves the finer penalty when \(t=0\) at the leading crossover.

## Archive context and numerical control

[S67](../../00-navigation/S67.md) separates relational information from a collapsed boundary read; here the whole Jacobi profile contributes the bulk but only \(Q(1)\) contributes the first boundary correction. [S139](../../00-navigation/S139.md) retains a priced constraint rather than assuming stationary interior conditions; this becomes the one Jacobi-coordinate quadratic penalty. [S238](../../00-navigation/S238.md) distinguishes a formal signed orbit from the original positive action; the feasible half-space must stay visible when changing the tilt variable. For the classical Jacobi coordinate normalization, see [Szegő, Orthogonal Polynomials, Chapter IV](https://doi.org/10.1090/COLL/023/05); this edge correction is specific to the logarithmic Bessel cumulant. The parent derivations give the monic norm and root sum directly.

Numerical replay compares the scaled edge to its substitution identity and solves the exact recentered scalar first-order condition for \(m=1\) at three effective lengths. The analysis, not quadrature, establishes the centering and the window.

```js
function bessel(z){
 const a=Math.abs(z),sgn=Math.sign(z);
 if(a<1e-3){const a2=a*a;return [a2/4-a2*a2/64,sgn*(a/2-a*a2/16)];}
 if(a<30){
  let b=1,s=1,d=0;
  for(let j=1;j<=200;j++){b*=a*a/(4*j*j);s+=b;d+=2*j*b/a;if(b<s*1e-17)break;}
  return [Math.log(s),sgn*d/s];
 }
 let b=1,s=1,d=0;
 for(let j=1;j<=12;j++){b*=(2*j-1)**2/(8*a*j);s+=b;d+=j*b;}
 return [a-.5*Math.log(2*Math.PI*a)+Math.log(s),sgn*(1-.5/a-d/(a*s))];
}
function edge(u,L=Infinity,root=0,der=false){
 let sum=0,h=.002,N=32000;
 for(let j=0;j<N;j++){
   const x=-32+(j+.5)*h;if(x<-L)continue;
   const t=L===Infinity?1:1+x/L;
   const W=L===Infinity?u:t*(t-root),ez=Math.exp(x),z=ez*W;
   const [f,fp]=bessel(z);
   let change;
   if(Math.abs(z)<1e-3&&x<0)change=der?z*z*z*ez*t/16:-(z**4)/64;
   else change=der?(-ez*t)*(fp-(x<0?z/2:0)):f-(x<0?z*z/4:0);
   sum+=h*Math.exp(-2*x)*change;
 }
 return sum;
}
const B1=edge(1),u=.25,shift=6*(2*u*(B1-Math.log(u)/4)-u/4);
if(Math.abs(edge(u)-u*u*(B1-Math.log(u)/4))>3e-7)throw Error('boundary scaling');
const table=[];
for(const L of [100,500,1000]){
 let lo=.7,hi=.85;
 for(let j=0;j<40;j++){
   const a=(lo+hi)/2,der=(a/3-1/4)/2+edge(u,L,a,true)/L;
   if(der<0)lo=a;else hi=a;
 }
 const a=(lo+hi)/2;
 table.push([L,L*(a-.75),edge(u,L,.75)]);
}
if(Math.abs(table[2][1]-shift)>.03)throw Error(JSON.stringify({table,shift}));
console.log({B1,shift,table});
```

## The centering constant is a Bessel-zero spectral sum

Let \(j_n\) be the positive zeros of \(J_0\), and put \(D_0=\sum_{n\ge1}(\log j_n)/j_n^2\). The [classical Watson product, §15.41](https://books.google.com/books/about/A_Treatise_on_the_Theory_of_Bessel_Funct.html?id=WNoIAQAAIAAJ) gives \(I_0(t)=\prod_{n\ge1}(1+t^2/j_n^2)\); comparing the \(t^2\) coefficient gives \(\sum_n j_n^{-2}=1/4\). The boundary integral can then be evaluated as
\[
 {\cal B}(1)=\int_0^\infty
 \frac{\log I_0(t)-(t^2/4)1_{\{t<1\}}}{t^3}\,dt
 =\frac18+D_0.
\]
For each factor, scale \(s=t/j_n\). The universal subtracted integral with \(\log(1+s^2)\) and cutoff at 1 is \(1/2\) by integration by parts; moving that cutoff to \(1/j_n\) adds \(\log j_n\). Interchanging sum and integral is legitimate by separate monotone summation of the nonpositive summands on \((0,1)\) and the nonnegative summands above 1; the two resulting integrals are finite. The identity exhibits the analytic centering as the derivative of a convergent spectral zeta at 2, not a zero-location assertion for Dirichlet \(L\)-functions.

Since \(J_j(1)=\binom{2j+2}{j}^{-1}\) and \(h_j=[(2j+3)\binom{2j+2}{j}^2]^{-1}\), one has \(J_m(1) J_{m-1}(1)/h_{m-1}=s_m\). The all-degree constant simplifies to
\[
 C_m=s_m\left(4D_0+\log\binom{2m+2}{m}\right).
\]
The endpoint normalization in a shifted Jacobi polynomial and the Bessel spectral sum now appear as separate terms.
