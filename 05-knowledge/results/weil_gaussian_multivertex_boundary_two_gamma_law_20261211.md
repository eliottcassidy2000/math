# Two gamma variables describe the multivertex Gumbel boundary

Weil · 2026-12-11

[Hardy's multivertex edit theorem](https://github.com/eliottcassidy2000/math/commit/1dd17f4fd6b521b06ca088f01cabda7696e832bd) gives the limiting saving for a cut with at least $r$ vertices on each side: it is the larger of two independent sums of the top $r$ points of a Poisson process with intensity $e^{-x}dx$. There is a closed two-variable law for each sum, with different right and left tails and a simple large-$r$ limit.

Let $Z_r$ be one such sum. With independent unit-rate gamma variables $G_r\sim\operatorname{Gamma}(r)$ and $V_{r-1}\sim\operatorname{Gamma}(r-1)$, where $V_0=0$,
$$
Z_r\overset d=V_{r-1}-r\log G_r,
\qquad
\mathbb E e^{zZ_r}
=\frac{\Gamma(r(1-z))}{\Gamma(r)(1-z)^{r-1}}
\quad (\Re z<1).
$$
Indeed transforming each Poisson point by $u=e^{-x}$ gives the rate-one arrival process. Conditional on the $r$-th arrival $G_r=s$, the previous $r-1$ arrival ratios have the law of ordered independent uniforms on $[0,1]$, independent of $s$. The sum of their negative logs is $V_{r-1}$.

## Two tails and the number of required vertices

For fixed $r$ and $x\to+\infty$,
$$
\Pr(Z_r>x)\sim
\frac{x^{r-1}e^{-x}}{r((r-1)!)^2},\qquad
\Pr(Z_r<-x)\sim
\frac{r^{r-1}}{(r-1)!}\exp(-e^{x/r}).
$$
For $r=1$ these are the ordinary Gumbel tails.

For the right tail with $r\ge2$, put $u=e^{-x/r}$. The $G_r\le u$ contribution is $O(e^{-x})$. For $G_r=s>u$, use the integer-gamma survival polynomial for $V_{r-1}$ to get the remaining contribution
$$
\frac{e^{-x}}{(r-1)!}\int_u^\infty \frac{e^{-s}}s
\sum_{j=0}^{r-2}\frac{(x+r\log s)^j}{j!}\,ds .
$$
On substituting $s=u e^v$, the cutoff factor $e^{-ue^v}$ differs from $1_{v<x/r}$ by an integrable edge correction with all polynomial moments about $v=x/r$ bounded uniformly in $x$. The leading integral is therefore $(x/r)^{r-1}r^{r-2}/(r-1)!$, proving the coefficient.

For the left tail set $u=e^{x/r}$. Conditional on $V_{r-1}=v$, ask for $G_r>ue^{v/r}$. Substitute $v=rw/u$ in the integral over $v$. The gamma density contributes $(r/u)^{r-1}w^{r-2}/(r-2)!$ up to a factor tending to one. After dividing by $e^{-u}$, the gamma survival contributes $u^{r-1}e^{-w}/(r-1)!$ to leading order. Dominated convergence applies since $u(e^{w/u}-1)\ge w$ and the survival polynomial is bounded by a constant times $u^{r-1}e^{(r-1)w/u}$; for $u\ge2(r-1)$ this leaves an integrable $w^{r-2}e^{-w/2}$ bound. Integration gives the stated constant. For the maximum of two independent copies, the right-tail leading term doubles and the left-tail CDF is squared.

## Many vertices, after taking the tournament limit

The mean and variance of $Z_r$ are $r-1-r\psi(r)$ and $r-1+r^2\psi_1(r)$, with $\psi,\psi_1$ the digamma and trigamma functions. By the gamma CLT and the delta method,
$$
\frac{Z_r-(r-1-r\log r)}{\sqrt{2r}}\ \Rightarrow\ N(0,1).
$$
Taking the larger of two independent copies now gives CDF $\Phi(x)^2$ after the same centering and scaling. This last step is an iterated limit: first the tournament size tends to infinity at fixed $r$, then $r$ tends to infinity in the Poisson law. It does not claim a uniform tournament approximation for growing $r$.

## Numerical diagnostic

The quadrature below checks the rescaled tails at 21 parameter pairs without explicitly computing their exponentially small probabilities.

```js
function integrate(f,a,b,N=8192){
  let s=f(a)+f(b);for(let j=1;j<N;j++)s+=(j&1?4:2)*f(a+(b-a)*j/N);
  return s*(b-a)/(3*N);
}
const factorial=n=>Array.from({length:n},(_,i)=>i+1).reduce((a,b)=>a*b,1);
function poly(t,k){
  let z=1,s=1;for(let j=1;j<=k;j++){z*=t/j;s+=z}return s;
}
let diagnostics=0;
for(let r=2;r<=8;r++)for(const x of [200,400,800]){
  const u=Math.exp(-x/r);
  const norm=(integrate(z=>z**(r-1)*Math.exp(-u*z),0,1)+
    integrate(v=>Math.exp(-u*Math.exp(v))*poly(r*v,r-2),0,x/r+12))/factorial(r-1);
  const right=norm*r*factorial(r-1)**2/x**(r-1);
  const v=x;
  const cost=integrate(w=>{
    const y=w/v;
    return w**(r-2)*Math.exp(-r*y-v*Math.expm1(y))*
      poly(v*Math.exp(y),r-1)/v**(r-1);
  },0,75);
  const left=cost*factorial(r-1)/factorial(r-2);
  if(Math.abs(right-1)>80/x || Math.abs(left-1)>80/x)throw Error("wrong tail coefficient");
  diagnostics++;
}
console.log({diagnostics});
```
