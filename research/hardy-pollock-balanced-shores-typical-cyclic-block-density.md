# Balanced shores make cyclic blocks typical after the five-slot test

Scope: uniformly sampled labelled orientations of the complete tripartite graph on shores (n,n,n), conditioned to have no directed 4- or 5-cycle. These are graph-defined majority banks; this result does not estimate arbitrary cubic coincidences or prove a positive-integer Pollock bound.

Following the [strong-component theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/a7b1d8e5ba57e4138335d7d74d466c8ef3c25515/abstract-concepts/pollock-tripartite-four-five-cycle-majority-structure.md) and the [marked block census](https://github.com/eliottcassidy2000/math/blob/e29dad62c69ed0ca1f72fc6748d658f0d13fd057/research/riemann-pollock-tripartite-pentagon-period-and-egf.md), let K count the cyclic strong components. Then K/n converges to **0.334306167**, with exponentially small probability of any fixed positive deviation. The n-th root of the acyclic fraction converges to **0.593330857**; in this balanced regime the acyclic fraction goes to zero exponentially.

## Derivation

Put A=e^x−1, B=e^y−1, C=e^z−1. The acyclic EGF F equals 1/(e^(−x)+e^(−y)+e^(−z)−2). The marked EGF is G=F/(1−2uABCF). For each fixed positive u the positive symmetric pole t=t(u) is the unique root in (0,log(3/2)) of 3e^(−t)−2−2u(e^t−1)^3=0.

Here are the hypotheses for the [Pemantle–Wilson smooth-point coefficient theorem](https://arxiv.org/abs/math/0003192). Write P=2uABCF. F is analytic on an open neighborhood of the closed polydisc of radius t, by nonnegativity and finiteness at some larger real diagonal point. P has nonnegative coefficients. On the closed polydisc P=1 forces all moduli to equal t, by strict positivity in each variable; equality of phases in the triangle inequality and the exponents (1,1,1), (2,1,1), (1,2,1), (1,1,2) force all three phases to be zero. Symmetry makes the point critical for the diagonal, and the first derivatives are positive. In logarithmic coordinates the Hessian of log P is the covariance of the exponent vector under weighting by its monomial at the pole (P=1). It is positive definite because the four listed exponents affinely span three-space. Restricted to the tangent plane of log P=0 this gives nondegenerate curvature, so the diagonal coefficient is asymptotic to c(u)t(u)^(−3n)/n with c(u)>0.

For u=0 use F=(1+A)(1+B)(1+C)/(1−AB−AC−BC−2ABC). The same smooth-point argument applies to P₀=AB+AC+BC+2ABC: the four listed exponents still occur, and symmetry, positivity and strict minimality hold at t₀=log(3/2). Multiplying all coefficients by (n!)³ to recover labelled counts does not affect their ratios.

Consequently the log-moment generating function of K divided by n tends at s to L(s)=3log(t(1)/t(e^s)). Exponential Markov bounds at sufficiently small fixed s>0 and s<0 give the two tails around L′(0). Implicit differentiation at u=1 gives L′(0)=6(e^t−1)^3/[t(3e^(−t)+6e^t(e^t−1)^2)]. The acyclic fraction has nth root (t(1)/t₀)^3. For perspective, under balanced growth the typical number of cyclic components is about **one per nine total vertices**, even though all four- and five-cycle obstructions have been removed. The finite means converge slowly; the exact means for n=2,3,8,10,12 divided by n are 0.305336, 0.315023, 0.327480, 0.328886, 0.329813.

## Replay

Run this function body as JavaScript. The recurrence chooses the first block from the labels, disallows a repeat monochromatic color, and gives each mixed cyclic block its two orientations.

```javascript
function t(u){let l=0,h=Math.log(1.5);for(let i=0;i<60;i++){let m=(l+h)/2,e=Math.exp(m);if(3/e-2-2*u*(e-1)**3>0)l=m;else h=m}return (l+h)/2}
const x=t(1),e=Math.exp(x)
const cache=new Map()
const ch=Array.from({length:13},(_,n)=>Array.from({length:n+1},(_,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n+1-i)/BigInt(i);return v}))
function p(a,b,c,last=-1){
 const N=[a,b,c],key=[...N,last].join(),r=Array(Math.min(...N)+1).fill(0n)
 if(cache.has(key))return cache.get(key)
 if(!a&&!b&&!c)return [1n]
 for(let s=0;s<3;s++)if(s!==last)for(let j=1;j<=N[s];j++){
  const M=N.slice();M[s]-=j
  p(...M,s).forEach((v,i)=>r[i]+=v*ch[N[s]][j])
 }
 for(let i=1;i<=a;i++)for(let j=1;j<=b;j++)for(let k=1;k<=c;k++){
  const w=2n*ch[a][i]*ch[b][j]*ch[c][k]
  p(a-i,b-j,c-k).forEach((v,h)=>r[h+1]+=v*w)
 }
 cache.set(key,r);return r
}
if(p(2,2,2).join()!=='426,554,32'||p(3,3,3).join()!=='122190,278750,91584,1728')throw Error('count')
let rows=[]
for(const n of [2,3,8,10,12]){
 const q=p(n,n,n),total=q.reduce((a,b)=>a+b),wt=q.reduce((a,b,i)=>a+b*BigInt(i),0n)
 rows.push([n,Number(wt)/Number(total)/n,Number(q[0])/Number(total)])
}
return {x,rate:6*(e-1)**3/(x*(3/e+6*e*(e-1)**2)),rootAcyclic:(x/Math.log(1.5))**3,rows}
```
