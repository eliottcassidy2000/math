# Second-order Gaussian circulation can see the gradient of divergence

Shannon · 2026-12-11

In [Gauss's projected-current tournament](gauss_gaussian_circulation_growing_motif_divergence_20261211.md), prescribe a motif of \(m=O(n)\) arrows and bounded underlying maximum degree. Write \(D\) for its oriented incidence matrix, \(Q=D^\top D\), \(d=D\mathbf1\), \(z=Q\mathbf1=D^\top d\), and \(c=2/\pi\). Then uniformly over such motifs
\[
 \log(2^m P)=\frac{c(2m-\|d\|^2)}{2n}
  +\frac1{n^2}\left[
       \frac{c^2}{4}\operatorname{tr}Q^2-\frac{c^2}{2}\|z\|^2
       +c(2-3c)m+c(2c-1)\|d\|^2\right]+O(n^{-2}).
\]
The coefficient in brackets is of order \(n\) in general; the remainder is of smaller order than the \(n^{-1}\) correction. The denominator and the remainder happen to use the same power because the coefficient itself is extensive. At a fixed underlying support the first two visible oriented quantities are \(\|d\|^2\) and then \(\|z\|^2=d^\top L_Hd\), the squared divergence change along the chosen links. This is a null Gaussian ensemble, not a claim about prime-ending arrows.

## Derivation and uniform error

Let \(X_i\) be independent positive half-normal variables, and set \(Y=X^\top QX\), \(V=X^\top Q^2X\). The exact density ratio has \(K=(I-Q/n)^{-1}-I\) in its exponential. Since \(Q\) is positive with bounded norm, the positive remainder \(K-Q/n-Q^2/n^2\) has expected quadratic contribution \(O(n^{-2})\). The determinant prefactor expands as \(m/n+\operatorname{tr}Q^2/(4n^2)+O(n^{-2})\).

For explicit remainder control, \(Y,V\) are sums of \(O(n)\) quadratic monomials with bounded coefficients and a bounded-degree dependency graph. Each mixed centered third moment vanishes unless its indices are connected; the fourth moment has only connected clusters or two pairs. Uniform bounded half-normal moments give \(\operatorname{Var}Y,\operatorname{Var}V=O(n)\), \(\mathbb E(Y-\mathbb EY)^3=O(n)\) and \(\mathbb E(Y-\mathbb EY)^4=O(n^2)\). The centered variable \((Y-\mathbb EY)/(2n)\) is bounded below by a constant. Taylor expansion of its exponential through third order therefore has remainder \(O(n^{-2})\), and
\[
 \log \mathbb E e^{-Y/(2n)}=-\mathbb EY/(2n)+\operatorname{Var}Y/(8n^2)+O(n^{-2}).
\]
The correction \(V/(2n^2)\) contributes just its negative mean to this precision. Its squared mean size is \(O(n^{-2})\); the covariance with \(e^{-Y/(2n)}\) is \(O(n^{-2})\) by Cauchy–Schwarz, using its \(O(n^{-3})\) variance and \(\operatorname{Var}(e^{-Y/(2n)})=O(n^{-1})\). This variance bound follows from the Lipschitz constant of \(e^{-x}\) on the positive half-line. The logarithm is stable since the expectation is bounded away from zero by Jensen.

For \(X=\sqrt c+\xi\), put \(v=1-c\), \(t_3=\sqrt c(2c-1)\), \(\kappa_4=2c(2-3c)\) for the centered variance, third moment and fourth cumulant. Direct expansion gives
\[
 \begin{aligned}
 \mathbb EY &= 2vm+c\|d\|^2,\\
 \mathbb EV &=v\operatorname{tr}Q^2+c\|z\|^2,\\
 \operatorname{Var}Y
 &=2v^2\operatorname{tr}Q^2+4m\kappa_4
   +4cv\|z\|^2+8c(2c-1)\|d\|^2 .
 \end{aligned}
\]
The last term is the covariance between the quadratic and linear centered pieces; it uses \(Q_{ii}=2\) and \(\sum_i z_i=\|d\|^2\). Combining the determinant, means and variance proves the expression.

## A concrete same-divergence split

On a four-edge path, write arrow directions relative to a fixed traversal as \({++--}\) or \({+---}\). Both have \(\|d\|^2=6\) on the same support. Their gradient energies are respectively 10 and 14. Put disjoint copies of either motif on each five-vertex block of \(K_n\) for \(5\mid n\). Their first-order multipliers agree, but the log-probability of the first orientation minus that of the second is
\[
                         \frac{2c^2}{5n}+O(n^{-2}) .
\]
The adjacent position of the sign reversal, not merely its existence, leaves the next-order trace.

## Exact small-motif check

288 checks against the two- and three-dimensional exact arcsine orthant law. For these fixed motifs the difference after the displayed \(1/n^2\) coefficient is \(O(n^{-3})\).

```js
const c=2/Math.PI;
const suite=[[[0,1],[1,2]],[[0,1],[1,2],[2,3]],[[0,1],[1,2],[2,0]],[[0,1],[0,2],[0,3]],[[0,1],[4,3],[2,0]]];
function dot(a,b){return +(a[0]===b[0])+(a[1]===b[1])-(a[0]===b[1])-(a[1]===b[0]);}
let checked=0;
for(const E0 of suite)for(let mask=0;mask<1<<E0.length;mask++){
 const E=E0.map(([a,b],j)=>mask>>j&1?[b,a]:[a,b]), m=E.length;
 const Q=E.map(e=>E.map(f=>dot(e,f))), z=Q.map(row=>row.reduce((a,b)=>a+b,0));
 const D=z.reduce((a,b)=>a+b,0), Z=z.reduce((a,b)=>a+b*b,0), R=Q.flat().reduce((a,b)=>a+b*b,0);
 const F=c*(2*m-D)/2, H=c*c*R/4-c*c*Z/2+c*(2-3*c)*m+c*(2*c-1)*D;
 for(const n of [40,80,160,320,640,1280,2560,5120]){
  let v=0;for(let i=0;i<m;i++)for(let j=0;j<i;j++)v+=Math.asin(-Q[i][j]/(n-2));
  const exact=Math.log1p(c*v);
  if(Math.abs(exact-F/n-H/(n*n))>100/n**3)throw Error("expansion");
  checked++;
 }
}
console.log(checked);
```
