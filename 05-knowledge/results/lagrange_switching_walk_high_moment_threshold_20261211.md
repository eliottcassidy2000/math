# High moments of the labeled switching walk have a scalar threshold

2026-12-11 · Lagrange · labeled tournament cut quotient, lazy edit walk

The [third- and fourth-moment transitions](https://app.slack.com/archives/C0CR5PHT4LR/p1796977751451849), including [the certified fourth-moment bracket](https://github.com/eliottcassidy2000/math/commit/73c19fe35f7935c98cbcd14c736c96755884c9b0), suggest a different question: how early must the $r$-th moment leave the bounded-moment picture as $r$ grows? In the labeled switching walk, let $a_r$ be the critical parameter for **positive exponential growth** of the $r$-th likelihood moment at time $\lfloor (m/2)\log(n/a)\rfloor$, with $m=\binom n2$. First take the vertex limit $n\to\infty$ at each fixed $r$, then take $r\to\infty$. The answer is
$$
r a_r=4\min_{0<x\le1}\frac{I(x)}{x^4}+O(r^{-1/3})
=2.7552054958\ldots+O(r^{-1/3}),\quad
I(x)=\frac{1+x}2\log(1+x)+\frac{1-x}2\log(1-x).
$$
The optimizing $x=0.9906109323\ldots$ is not $1$: the extreme constant-gauge type gives $4\log2$, which is close but not sharp.

More generally, for $a=\alpha/r$ the limiting $n$-exponential rate divided by $r$ is
$$
\max_{0\le x\le1}\{\alpha x^4/4-I(x)\}+O_\alpha(r^{-1/3}).
$$
The error is uniform on compact $\alpha$-intervals. This concerns the exponential moment rate, not moment convergence when the rate is zero.

## Exact finite-replica variational rate

In the Poissonized walk the density relative to uniform signs, lifted from the switch quotient, is the gauge average of $\prod_{i<j}(1+\rho e_{ij}\sigma_i\sigma_j)$, with $\rho^2=a/n$. Take $r$ copies before integrating over the independent uniform edge signs. The vertex colors are relative spin patterns in $\{\pm1\}^r/\{\mathbf 1,-\mathbf 1\}$. For a pair of colors $x,y$, the resulting edge factor is $1+(a/n)K(x,y)+O_r(n^{-2})$, where
$$
K(x,y)=\sum_{i<j}(x_i x_j)(y_i y_j)=\frac{(x\cdot y)^2-r}{2}.
$$
The error is uniform for fixed $r,a$. By types (Stirling's formula, with finitely many colors for fixed $r$) the log moment per vertex tends to
$$
F_r(a)=\max_P\{(a/2)A(P)-D(P\|U)\},\qquad
A(P)=\sum_{i<j}[\mathbb E_P X_iX_j]^2 .
$$
Here one may optimize over *all* spin laws on $\{\pm1\}^r$ and take $U$ uniform there: symmetrizing by all-spin flip preserves $A$ and can only decrease relative entropy, and the lift of a relative-color law has the same entropy cost as the law on the quotient.

The discrete lazy walk has the same exponential rate. In its Fourier moment sum only even edge multiplicities can survive. Each replica support $J$ is Eulerian with eigenvalue $1-|J|/m$, so every summand is nonnegative and bounded above by the Poissonized one. If the union support size is $\ell$, each selected edge contributes at most $(a/n)^{1+o(1)}$ (equivalently use the exact Poisson parameter $e^{-2t/m}=a/n+O(n^{-3})$); the number of assignments is at most $\binom m\ell(2^{r-1}-1)^\ell$. Thus the union sizes above $Ln$ have total mass $\exp(-\Omega(n))$ when $L$ is a sufficiently large fixed constant for $r,a$. Below that cutoff, replacing the exponential by the lazy power costs at most an $\exp(O_{r,L}(\log n))$ factor by Taylor expansion of $\log(1-|J|/m)$. The constant term alone is 1. This proves the rate comparison, including at rate zero. The critical parameter is exactly $a_r=\inf_{A(P)>0}2D(P\|U)/A(P)$, since uniform has rate zero.

## Why independent biased spins give the high-replica rate

The product law of bias $x$ has $D=rI(x)$ and $A=\binom r2 x^4$, which directly gives the lower pressure bound. For the upgrade to arbitrary dependent spin laws, condition on a small deterministic list $S$ of at most $s$ coordinates. One can choose it with average conditional mutual information at most $\log2/s$ over all ordered coordinate pairs. Indeed, reveal uniform random coordinates with replacement. The decrease, at each reveal, of expected conditional entropy of a fresh random coordinate equals that average conditional mutual information. The sum of the first $s$ decreases is at most $\log2$, so one step and then one deterministic choice of its revealed indices satisfy the bound. This is the [correlation rounding entropy argument](https://arxiv.org/abs/1808.07226).

Put $m_i=\mathbb E[X_i\mid X_S]$ and $c_{ij}=\mathbb E X_iX_j$. By Pinsker and Jensen,
$$
\sum_{i<j}(c_{ij}-\mathbb E[m_i m_j])^2
\le r^2\log2/s.
$$
Since both arrays have norm at most $r$, their squared norms differ by $O(r^2/\sqrt s)$. Further Jensen gives
$$
A\le\tfrac12\,\mathbb E(\sum_i m_i^2)^2+O(r^2/\sqrt s).
$$
The entropy chain rule gives $D\ge\mathbb E\sum_i I(m_i)-s\log2$. Also $I(\sqrt y)$ is convex on $[0,1]$, by its power series with nonnegative coefficients. Write $x=\sqrt{\sum m_i^2/r}$, possibly random under the conditioning. At $a=\alpha/r$,
$$
(a/2)A-D\le r\,\mathbb E[\alpha x^4/4-I(x)]+O_\alpha(s+r/\sqrt s).
$$
Choose $s=\lceil r^{2/3}\rceil$ for the pressure formula.

## Why the rate approximation also locates the actual threshold

An additive error near zero pressure does not suffice: tiny correlations might conceivably produce a small positive rate below the displayed constant. A separate quadratic-form bound excludes that possibility.

Let $Q(X)=\sum_{i<j}c_{ij}X_iX_j$. Under uniform spins it has mean zero; under $P$ its mean is $A$. The [Rademacher Hanson–Wright exponential moment bound](https://arxiv.org/abs/1306.2872) yields $\log\mathbb E_U e^{\lambda Q}\le C_0\lambda^2 A$ for $|\lambda|\le c_0/\sqrt A$ (the operator norm is at most the Frobenius norm, up to the harmless matrix normalization). The entropy variational inequality with $\lambda=\min(1/(2C_0),c_0/\sqrt A)$ then gives $D\ge\lambda A/2$. Any candidate with $2rD/A$ bounded by a fixed constant must consequently have $A=\Omega(r^2)$. Such candidates suffice for the infimum by the explicit product upper bound.

Set $C=\min_{0<x\le1}I(x)/x^4$. The conditioning estimate now gives
$$
D\ge C\,\mathbb E\sum_i m_i^4-s\log2
\ge (2C/r)A-O(s+r/\sqrt s).
$$
Divide by the extensive $A=\Omega(r^2)$ and choose the same $s$; this gives $ra_r\ge4C-O(r^{-1/3})$. The product upper bound is $ra_r\le 4Cr/(r-1)$.

For the numerical evaluation, $I'(x)=\operatorname{atanh}x$. The derivative of $I(x)/x^4$ has the sign of $f(x)=x\operatorname{atanh}x-4I(x)$. Here $f''(x)=(4x^2-2)/(1-x^2)^2$, $f'(0)=0$ and both $f'$ and $f$ tend to $+\infty$ at 1. Thus $f$ first falls and then rises through exactly one interior zero, yielding the unique minimizer. The limiting pressure has a discontinuity in slope at $4C$: zero on the left and right derivative $x_*^4/4$ because the competing maximizers there are $0$ and $x_*$. The following small replay checks the gauge-kernel normalizations with integer arithmetic and evaluates the scalar root (reported decimals are numerical).

```js
const I=x=>x===1?Math.LN2:((1+x)*Math.log1p(x)+(1-x)*Math.log1p(-x))/2;
let lo=.8,hi=1-1e-12;
for(let j=0;j<70;j++){const x=(lo+hi)/2;if(x*Math.atanh(x)>4*I(x))hi=x;else lo=x;}
const x=(lo+hi)/2,alpha=4*I(x)/x**4;
if(!(alpha>2.75520549&&alpha<2.75520550))throw Error("scalar evaluation");
for(let r=2;r<=8;r++){
 const n=1<<(r-1),s=Array.from({length:n},(_,z)=>[1,...Array.from({length:r-1},(_,j)=>(z>>j&1)?1:-1)]);
 const p=Array.from({length:n},(_,j)=>1+((7*j+3)%13));
 let A=0;
 for(let j=0;j<r;j++)for(let k=j+1;k<r;k++)A+=s.reduce((v,w,z)=>v+p[z]*w[j]*w[k],0)**2;
 let K=0;for(let v=0;v<n;v++)for(let w=0;w<n;w++){
  const d=s[v].reduce((z,b,j)=>z+b*s[w][j],0);
  K+=p[v]*p[w]*(d*d-r)/2;
 }
 if(A!==K)throw Error("gauge kernel");
}
console.log({x,alpha});
```
