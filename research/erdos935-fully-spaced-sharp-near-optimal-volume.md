# Sharp near-optimal volume for fully spaced confirmation banks

The [finite-horizon stretch law](https://github.com/eliottcassidy2000/math/commit/aebe88d9926d8655d11e139a28d3365950461b26) and [Euler's classification of all maximizers](https://github.com/eliottcassidy2000/math/commit/7327e61fbda28134142f085370784db29ae55038) give the optimal fixed schedules. In the strict split regime the count alone does not give the volume of nearly optimal schedules. Here is the full leading volume, with the weight of each named cut set.

Let \(k\ge2r,\ r\ge2,\ Z>0,\ s=e^{-\delta}>1-1/r\). Use Lebesgue measure on the surplus-gap simplex \(\{z\in\mathbb R_{\ge0}^{n}:\sum_i z_i\le Z\}\), with \(n=k-1\) and physical gaps \(\delta+z_i\). Put
\[
 m=\lfloor k/r\rfloor-1,\quad \rho=e^{-Z/m},\quad
 G=s^{r-1}(rs-r+1),\quad B=s^{r-1}(1-s),\quad \lambda=G\rho .
\]
Each maximizing support \(S\) consists of \(m\) cuts in \([r,k-r]\) spaced at least \(r\) apart, all with surplus \(Z/m\). Define \(J_i=\{j\in S:|i-j|<r\}\) for \(i\notin S\), and
\[
 \kappa_i(S)=\begin{cases}
  (1-\rho)\left((|J_i|-1)G+B\sum_{j\in J_i}|i-j|\right),&r\le i\le k-r,\\[2pt]
  \lambda+B\min(i,k-i)+(1-\rho)\sum_{j\in J_i}(G+B|i-j|),&\text{otherwise}.
 \end{cases}
\]
Every \(\kappa_i\) is positive. If \(U_*\) is the optimal coefficient, the volume of \(\{U_*-U(z)\le\varepsilon\}\) is asymptotic, as \(\varepsilon\downarrow0\), to
\[
 \varepsilon^{\nu}\,
 \frac{(2\pi/\lambda)^{(m-1)/2}}{\sqrt m\,\lambda\,\Gamma(1+\nu)}
 \sum_S\frac1{\prod_{i\notin S}\kappa_i(S)},
 \qquad \nu=n-\frac{m-1}{2}.
\]
For uniform probability on the surplus-gap simplex, multiply by \(n!/Z^n\). This is exact in the limiting pulse model under the full-spacing restriction.

## Read the derivative in the same named cut frame

At the tight grid, \(\partial_i U=G\) for an interior cut; at a boundary cut the window and hull counts are both \(\min(i,k-i)\), giving \(\partial_i U=-B\min(i,k-i)\). At a selected cut of \(S\), the derivative at the optimum is \(\lambda\): no length-\(r\) window or hull monomial contains two selected cuts. If \(j\) is selected and \(1\le d=|i-j|<r\), the counts of window and hull monomials containing both are \(r-1-d\) and \(r-d\). Neither count is truncated, since \(j\) is at least \(r\) probe positions from either end in the gap-index sense. The mixed derivative at the grid is therefore
\[
 s^{r-1}\bigl((r-1-d)-s(r-d)\bigr)=-G-Bd .
\]
The derivative at the optimum equals its grid value plus \((1-\rho)\) times the sum of these mixed derivatives: each monomial can contain at most one selected cut. This proves \(\kappa_i=\lambda-\partial_i U\). Every unselected interior site has a neighbor in \(J_i\), since otherwise it would be possible to add one more separated interior cut, contradicting the maximal cardinality \(m\). The displayed formulas now give strict positivity.

## Linear leakage and quadratic imbalance

Near the maximizer \(z^S\), use coordinates \(y_i=z_i\) for \(i\notin S\), unused horizon \(t=Z-\sum z_i\), and active imbalance \(w\in\mathbb R^m\) with \(\sum w_j=0\), where
\[
 z_j=Z/m+w_j-(t+\sum y_i)/m,\qquad j\in S .
\]
The Jacobian with Euclidean measure on the imbalance subspace is \(1/\sqrt m\): changing \(t\) moves the active mean in the direction \(-\mathbf 1/m\) of length \(1/\sqrt m\); inactive-coordinate columns give an identity block. Taylor expansion yields
\[
 U_*-U=\lambda t+\sum_{i\notin S}\kappa_i y_i+\frac{\lambda}{2}\|w\|^2+
 o(t+\sum y_i+\|w\|^2).
\]
The active Hessian is \(-\lambda I\) because active cuts are separated. Every remaining quadratic term either contains two leakage/unused-horizon variables or a product of one with \(w\), hence is lower-order in the stated scale.

By compactness, sufficiently near-optimal points lie in disjoint neighborhoods of the finitely many maximizing supports. Rescale \(t,y_i\) by \(\varepsilon\), and \(w\) by \(\sqrt\varepsilon\). Strict positivity gives bounded rescaled sublevel sets, and their limit is the linear-plus-quadratic unit sublevel set. Integrating the quadratic ball over the positive simplex gives \((2\pi/\lambda)^{(m-1)/2}/[\Gamma(1+\nu)\lambda\prod\kappa_i]\), before the Jacobian. Sum over supports. Thus nearby surplus leaks at linear cost, while redistributing surplus among the chosen cuts costs only quadratically. Distinct optimal supports can contribute different weights even when their exact maximum score is identical.

The [Ferrers rounding banks](https://github.com/eliottcassidy2000/math/commit/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0) suggest recording the named gap, not merely its budget; [Toda's marked Smith clock](https://github.com/eliottcassidy2000/math/commit/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64) separates the normal leakage read from the tangent redistribution; the [quartic moment near-optimal locking](https://github.com/eliottcassidy2000/math/commit/3f934de5) suggests quantifying the stability after classifying exact optimizers. Here the two deficit scales and their common-volume constants follow from one local expansion.

## Example: equally optimal, unequally robust

For \(k=7,\ r=2,\ s=3/4,\ \rho=1/2\), the three optimal cut sets are \(\{2,4\},\{2,5\},\{3,5\}\). The two extreme sets have off-support margin product \((21/32)(3/8)^2(3/32)\), while the middle set has \((21/32)^2(3/32)^2\). Its leading volume is \(16/7\) times either reflected alternative. Conditional on being \(\varepsilon\)-optimal, the three limiting probabilities are \(7/30,\ 8/15,\ 7/30\), not \(1/3\) each.

## Derivative replay

```js

function test(){
let checked=0;
for(let r=2;r<=8;r++)for(let k=2*r;k<=5*r+3;k++){
const s=1-.4/r,n=k-1,m=Math.floor(k/r)-1, rho=.7,g=s**(r-1)*(r*s-r+1),c=s**(r-1)*(1-s),S=Array.from({length:m},(_,j)=>(j+1)*r);
const x=Array.from({length:n},(_,i)=>s*(S.includes(i+1)?rho:1));
for(let i=1;i<=n;i++){
let dU=0;
for(const [len,sgn] of [[r-1,-1],[r,1]])for(let a=1;a+len-1<=n;a++)if(a<=i&&i<a+len)dU+=sgn*x.slice(a-1,a+len-1).reduce((u,v)=>u*v,1);
const base=(r<=i&&i<=k-r)?g:-c*Math.min(i,k-i);
const calc=S.includes(i)?g*rho:base-(1-rho)*S.filter(j=>Math.abs(i-j)<r).reduce((u,j)=>u+g+c*Math.abs(i-j),0);
if(Math.abs(calc-dU)>1e-10)throw Error([r,k,i,calc,dU]);checked++;
}
}
return checked;
}
console.log(test()); // 2688 coordinate derivatives
```
