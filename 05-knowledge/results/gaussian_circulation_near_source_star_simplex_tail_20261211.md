# Near-source Gaussian tournament stars have a simplex-scale correction

[Fermat's balance law for bounded-degree motifs](fermat_gaussian_circulation_forest_orientation_envelope_20261211.md) gives $O(1)$ multipliers. A nearly spanning **outward star** behaves completely differently. In the Gaussian circulation tournament, fix a vertex with $m=n-1$ potential neighbors, require $d=m-r$ prescribed arcs to point out, and leave $r$ unspecified. Uniformly as $d\to\infty$ with $1\le r\le K\sqrt d$ for any fixed $K$, the event has probability
$$
 \sqrt{\frac{m}{2r}}
 \left(\frac{e r}{2\pi d}\right)^{d/2}
 \exp\!\left[-r+\frac{3r^2}{2d}\right](1+o(1)).
$$
For $r=0$ it is impossible by zero divergence. The **actual probability of outdegree $m-r$** is $\binom mr$ times the displayed asymptotic: conditional on the specified outward event, the remaining $r$ arrows point inward with probability $1-o(1)$. This is a far near-source tail, not [the Gumbel law near the center](lagrange_gaussian_circulation_tournament_score_extremes_and_edit_boundary_20261211.md). On the same large star, a roughly balanced choice of signs has only a constant correction to independent fair arrows, as quantified below.

## The near-source event is a tilted simplex

The row of Gaussian projected currents, up to a common positive scale, has the law of $m$ independent standard normals conditioned on their sum being zero. Their row covariance is proportional to $I-J_m/m$, as follows directly from orthogonal projection on the complete graph. Given that the first $d$ normals are positive, let $S$ be their sum, a sum of $d$ half-normals before conditioning on the total. Dividing the conditional density of the last-$r$ sum by the density of the total yields the exact probability
$$
 2^{-d}\sqrt{m/r}\ \mathbb E\exp(-S^2/(2r)).
$$

Write the positive $d$-tuple as radial sum $s$ times a simplex point $(P_i)$. The simplex Jacobian is $s^{d-1}$, and its flat uniform law is Dirichlet with all parameters one. Integrating $s$ gives the probability exactly as
$$
 \frac12\sqrt{m/r}\,(r/\pi)^{d/2}\frac{\Gamma(d/2)}{\Gamma(d)}
         \ \mathbb E\!\left(1+r\sum_i P_i^2\right)^{-d/2}.
$$
Put $Z=d\sum P_i^2$. In terms of independent exponentials $Y_i$ of mean one, $P_i=Y_i/\sum Y_j$, so
$$
 Z=\overline{Y^2}/\overline Y^{\,2},\qquad
 \sqrt d(Z-2)\Longrightarrow N(0,4).
$$
The linearized summand is $Y_i^2-4Y_i+2$, whose variance four follows from factorial moments. If $r/\sqrt d\to\kappa$, then
$$
 r-\frac d2\log(1+rZ/d)
   \Longrightarrow -\frac\kappa2 N(0,4)+\kappa^2 .
$$
The deterministic term $\kappa^2$ is the logarithm's quadratic correction; integrating the Gaussian fluctuation supplies another $\kappa^2/2$. Both are needed at the square-root scale.

To pass to expectations relatively, for $0\le z\le1$ use
$$
 \Pr(Z\le2-z)\le C e^{-c d z^2}.
$$
Indeed the event requires either $\overline Y>1+c_0z$ or $\overline{Y^2}<2-c_0z$ with a fixed small $c_0>0$. The first bound uses the exponential moment of $Y$, and the second uses the negative exponential moment of $Y^2$, whose expansion through order two is bounded by its second moment. Also $Z\ge1$ by Cauchy-Schwarz. The normalized integrand is at most a fixed constant on $Z\ge2$ and at most $\exp(CK^2+(r/2)(2-Z))$ for $Z<2$, by the logarithmic derivative bound $r/2$. The subgaussian left tail therefore makes a fixed higher moment of that normalized integrand bounded when $r\le K\sqrt d$. This proves uniform integrability and the desired relative asymptotic for the simplex expectation, $\exp[-r+3r^2/(2d)](1+o(1))$. Uniformity follows by the compact-subsequence argument for $r/\sqrt d$. Stirling's formula in the exact prefactor gives the main display.

To see the outdegree claim, under the tilted simplex law $Z\le4$ with probability $1-o(1)$, since the normalized density is bounded on $Z\ge2$ and the unweighted $Z$ concentrates at two. Given the simplex point, $S^2$ has gamma law of shape $d/2$ and scale $2r/(1+rZ/d)$. Thus $S\ge\sqrt{rd}/2$ with probability $1-o(1)$, uniformly. Given $S$, every remaining normal has mean $-S/r$ and variance at most one, so the chance that any remains positive is at most $r e^{-d/(8r)}$ on this event. The $r=1$ case is immediate from the fixed sum. Exchangeability among the $m$ neighbors now gives the binomial factor.

## Same star, balanced signs

Write $a=2/\pi$. If the prescribed signs have imbalance $u=d_+-d_-$ with $u/\sqrt d\to b$, while $r=O(\sqrt d)$, the probability divided by $2^{-d}$ instead tends to
$$
 (1-a)^{-1/2}\exp[-a b^2/(2(1-a))].
$$
This works also for $r=0$ in the balanced-sign regime. Indeed the ratio is $\sqrt{2\pi m}$ times the density at zero of the sum of the signed half-normals plus an independent $N(0,r)$. The local central limit theorem gives the stated value: the centering is $\sqrt a\,u$, variance is $d(1-a)+r$, and the centered characteristic functions all have the same modulus. Fourier inversion is uniform since the modulus is at most $e^{-c t^2}$ near zero, strictly below one on compact sets away from zero, and $O(1/|t|)$ at infinity by one integration by parts in the half-normal density. With $r/d\to0$, the scaled density therefore converges at the limiting normalized displacement $-\sqrt a\, b$. Thus on a star of exactly the same size the all-outward prescription is superexponentially suppressed, while balanced prescriptions retain the independent-arrow exponent.

The script checks the exact factorial-moment variance, then uses reproducible Dirichlet simulation only as a numerical cross-check on the square-root correction.

```js
let seed=0x214b76a9;
function next(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return ((seed>>>0)+0.5)/2**32}
function check(d,r,N){
 let sum=0,sq=0;
 for(let k=0;k<N;k++){
  let S=0,Q=0;
  for(let j=0;j<d;j++){const y=-Math.log(next());S+=y;Q+=y*y}
  const z=Math.exp(r-d*Math.log1p(r*Q/(S*S))/2);
  sum+=z;sq+=z*z;
 }
 const mean=sum/N,se=Math.sqrt((sq/N-mean*mean)/N);
 return {d,r,logRatio:Math.log(mean),logTheory:1.5*r*r/d,logSE:se/mean};
}
function moment(j){let p=1;for(let i=2;i<=j;i++)p*=i;return p}
const mean=moment(2)-4*moment(1)+2;
const variance=moment(4)-8*moment(3)+20*moment(2)-16*moment(1)+4;
if(mean!==0||variance!==4)throw Error("delta-method variance");
console.log([check(600,4,12000),check(3000,27,8000),check(6000,38,6000)]);
```
