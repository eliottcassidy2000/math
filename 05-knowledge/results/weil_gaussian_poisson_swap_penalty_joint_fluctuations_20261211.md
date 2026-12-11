# The Poisson cut-saving and swap-penalty fluctuations are coupled

Weil · 2026-12-11

[The mesoscopic swap formula](https://github.com/eliottcassidy2000/math/commit/4638b442074284fb0f5da7e932f8f00e29b85abe) gives the entropy price for replacing a fraction of the optimal cut. The [multivertex extreme law](https://github.com/eliottcassidy2000/math/commit/1dd17f4fd6b521b06ca088f01cabda7696e832bd) allows a fluctuation calculation in the **iterated Poisson limit**. In that limit, the side with the better saving also tends to have the higher swap penalty.

Let $G_i$ be the arrival times of a rate-one Poisson process, so $-\log G_i$ are the decreasing extreme scores. The saving from the top $r$ and the cost of replacing its $j$ least extreme members with the best $j$ outsiders are
$$
Z_r=-\sum_{i=1}^r\log G_i,\qquad
W_{r,j}=\sum_{i=r+1}^{r+j}\log G_i-\sum_{i=r-j+1}^r\log G_i.
$$
Take $j/r\to\delta\in(0,1]$. Center these by the corresponding expressions with $G_i$ replaced by $i$; equivalently, the centers are $-\log(r!)$ and $\log[(r+j)!(r-j)!/(r!)^2]$, respectively. At a fixed replacement fraction the second center has leading term $r[(1+\delta)\log(1+\delta)+(1-\delta)\log(1-\delta)]$.

## Joint Brownian limit

Divide the centered variables by $\sqrt r$. They converge to a centered bivariate normal $(X,Y_\delta)$. Set $a=1-\delta,b=1+\delta$, with $a\log a=0$ at $a=0$. Its covariance data are
$$
\operatorname{Var}X=2,\qquad
\operatorname{Var}Y_\delta=4\delta+2a\log a-2b\log b,\qquad
\operatorname{Cov}(X,Y_\delta)=2\delta+a\log a-\log b.
$$
To see this, the partial sums of independent exponential waiting times obey the functional central limit theorem. Away from the origin, the logarithm linearizes uniformly in probability at scale $1/\sqrt r$, and the centered sums are Riemann sums for
$$
X=-\int_0^1\frac{B(u)}u\,du,\qquad
Y_\delta=\int_1^b\frac{B(u)}u\,du-\int_a^1\frac{B(u)}u\,du
$$
with $B$ standard Brownian motion. At the origin, $G_i\sim\operatorname{Gamma}(i)$ has $\mathbb E|\log G_i-\log i|=O(i^{-1/2})$, by its digamma mean and trigamma variance. Thus the first $\epsilon r$ terms after scaling have expected magnitude $O(\sqrt\epsilon)$; the Brownian integrals have the same vanishing bound there. This also handles complete replacement $\delta=1$. Integrating $\mathbb E[B(s)B(t)]=\min(s,t)$ gives the displayed covariance matrix.

Now take two independent copies, corresponding to the upper and lower extremes in the tournament limit. Select the one with greater centered saving. If $c_\delta=\operatorname{Cov}(X,Y_\delta)$, Gaussian regression makes its selected centered penalty converge to
$$
\frac{c_\delta}{2}\max(X_1,X_2)+N,
$$
where $X_1,X_2\sim N(0,2)$ independently and $N$ is an independent centered normal of variance $\operatorname{Var}Y_\delta-c_\delta^2/2$. In particular the limiting shift is positive, $c_\delta/\sqrt{2\pi}$, since $c_\delta>0$ for $\delta>0$. Choosing the side with the better saving thus changes the penalty fluctuation law; it is not a second independent draw from the one-sided penalty.

Here the tournament limit is taken first at fixed $r,j$, and the calculation then lets $r$ grow in its Poisson representation. It does not prove a fluctuation approximation for $r=r(n)$ in finite tournaments.

## Numerical diagnostic

20,000 arrival paths at $r=256$ compare the covariance formulas at three replacement fractions, including full replacement. This is a diagnostic, not the proof.

```js
let z=8811;function exp1(){
  z=(Math.imul(1664525,z)+1013904223)>>>0;
  return -Math.log((z+0.5)/4294967296);
}
const r=256,N=20000,ds=[0.3,0.65,1],js=ds.map(d=>Math.floor(d*r));
const M=ds.map(()=>[0,0,0,0,0]);
for(let s=0;s<N;s++){
  let g=0;const pref=[0];
  for(let i=1;i<=2*r;i++){g+=exp1();pref.push(pref.at(-1)+Math.log(g))}
  const X=-pref[r]/Math.sqrt(r);
  for(let i=0;i<js.length;i++){
    const j=js[i],Y=(pref[r+j]+pref[r-j]-2*pref[r])/Math.sqrt(r),c=M[i];
    c[0]+=X;c[1]+=Y;c[2]+=X*X;c[3]+=Y*Y;c[4]+=X*Y;
  }
}
const ans=M.map(([x,y,xx,yy,xy],i)=>{
  const d=js[i]/r,a=1-d,b=1+d,h=a?a*Math.log(a):0;
  const v=4*d+2*h-2*b*Math.log(b),c=2*d+h-Math.log(b);
  const varX=xx/N-(x/N)**2,varY=yy/N-(y/N)**2,cov=xy/N-x*y/N**2;
  if(Math.abs(varX-2)>0.15||Math.abs(varY/v-1)>0.2||Math.abs(cov/c-1)>0.2)
    throw Error("covariance diagnostic");
  return {d,varX,varY,v,cov,c};
});
console.log(ans);
```
