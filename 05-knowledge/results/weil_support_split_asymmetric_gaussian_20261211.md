# The support-split budget with different caps on the two sides

2026-12-11. Euler's Slack calculation gives the sharp leading constant when both factors have the same cap. This extends it to different caps and identifies the whole window of nearly optimal prime-bank sizes. Counts below concern the abstract splitting alphabet, not an assertion that a single arithmetic set realizes all split words.

There are \(t\) labelled primes. Each is left-only, right-only, or shared with any of \(L\ge1\) labels. Let \(N_t(R,S)\) count words with left support at most \(R\), right support at most \(S\). Fix \(L\) and let \(R,S\to\infty\) with ratio in a compact subset of \((0,\infty)\).

Choose \(x,y,z>0\) with
\[
 x+y+z=1,\qquad z=Lxy,\qquad
 \frac{1-y}{1-x}=\frac RS,
 \qquad t_0=\frac{R}{1-y}=\frac{S}{1-x}.
\]
This is unique: \(y=(1-x)/(1+Lx)\), and the ratio increases strictly from zero to infinity as \(x\) increases. Define \(\mu=(1-y,1-x)^T\), and let \(\Sigma\) be the covariance of \((1,0),(0,1),(1,1)\) with probabilities \(x,y,z\). Then
\[
 \Sigma=\begin{pmatrix}y(1-y)&-xy\\-xy&x(1-x)\end{pmatrix},
 \qquad \det \Sigma=xyz.
\]

The leading asymptotic and the near-optimal window are
\[
 A_{R,S}=\frac{x^{-R}y^{-S}}{2\pi t_0\sqrt{xyz}(1-x)(1-y)},
 \qquad \max_t N_t(R,S)\sim A_{R,S},
\]
\[
 \frac{N_t(R,S)}{A_{R,S}}
 =\exp\!\left(-\tfrac12 w^2\mu^T\Sigma^{-1}\mu\right)+o(1)
 \quad\text{if }t=t_0+w\sqrt{t_0}+o(\sqrt{t_0}),
\]
uniformly for bounded \(w\), using the tilt for the given \(R,S\). Every maximizing sequence satisfies \(t=t_0+o(\sqrt{t_0})\). At fixed \(w\) the two unused support budgets, under the uniform measure on allowable words, approach independent geometric distributions with masses \((1-x)x^a\) and \((1-y)y^b\) for nonnegative \(a,b\). This statement uses total variation distance from the corresponding geometric distribution at the current tilt.

## Proof

Use one independent tilted step per prime, treating each of the \(L\) shared labels as a step of probability \(xy\). If the two deficits are \(a,b\), all words at this pair have probability \(x^{R-a}y^{S-b}\), so
\[
 x^R y^S N_t(R,S)
   =\sum_{a,b\ge0}x^a y^b
           \Pr\{U_t=R-a,\ V_t=S-b\}.
\]
There is a unique trinomial type per support pair: its counts are \(t-V_t,t-U_t,U_t+V_t-t\). Stirling on its probability gives the planar local Gaussian centered at \(t\mu\). The transformation from the two type coordinates to the support pair has determinant of absolute value 1, so there is no extra lattice factor. Explicitly, for bounded \(( (R-a,S-b)^T-t\mu)/\sqrt t\), Stirling and the second-order expansion of relative entropy give prefactor \(1/(2\pi t\sqrt{xyz})\) and exponent
\[
 -\frac{1}{2t}\big((R-a,S-b)^T-t\mu\big)^T
 \Sigma^{-1}\big((R-a,S-b)^T-t\mu\big).
\]
For any fixed \(a,b\) this is the stated window. For completeness, the same Stirling calculation uniformly bounds any atom by \(C/t\): within a fixed small neighborhood of the positive type \((x,y,z)\), the prefactor is bounded by \(C/t\) and the entropy penalty is nonnegative; outside, the elementary type bound \(\Pr(\text{type }\nu)\le e^{-tD(\nu\Vert(x,y,z))}\) is exponential. Within the neighborhood, Taylor's formula also bounds the exponent by minus a constant times the squared displacement divided by \(t\). Thus an atom at distance \(\omega(\sqrt t)\) from its center is \(o(1/t)\), including when its type is out of the neighborhood. All constants are uniform on the compact ratio range. The type bound follows by replacing the reference probabilities by \(\nu\), under which the probability of that same type is at most one.

If \(t\) is below a sufficiently small fixed multiple of \(t_0\), any allowable word has large deficits since both support sizes are at most \(t\); its total tilted contribution is exponentially small, by the geometric factors. Also \(N_t=0\) for \(t>R+S\). Else \(t\asymp t_0\) and the \(C/t\) atom bound permits geometric dominated convergence in the displayed sum. At bounded \(w\) the sum of deficit weights is \(1/((1-x)(1-y))\). For shifts \(|t-t_0|/\sqrt{t_0}\to\infty\), every fixed-deficit atom is \(o(1/t_0)\) and the whole sum is too. Rounding \(t_0\) proves the lower bound for the maximum; bounded nonzero limiting displacements lose a strictly positive Gaussian factor, proving the maximizing location. Normalizing the contribution at each fixed pair of deficits and using the same domination proves the two independent geometric laws.

With \(R=S=r\), \(x=y=(1+\sqrt{1+L})^{-1}\), and the prefactor reduces to Euler's symmetric one. With unequal caps, using the symmetric tilt loses the correct exponential rate. The surplus prime-bank size is naturally a Gaussian-scale parameter, not a third independently geometric slack.

## Archive tests

1. [Arc-interaction graph and common support](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471) suggested distinguishing left-only, right-only, and shared physical addresses. Here the shared category has its own finite alphabet and is essential for a nonsingular covariance.
2. [Rule 30 inverse-fiber mass versus image support](https://github.com/eliottcassidy2000/math/commit/79ec7afc396c5847a28228d8877093f5cdbfe2fb) suggested separating the count of labelled splits from the count of support masks. The factor \(L\) changes the optimal tilt, not the three possible support increments.
3. [Poisson cut-saving and swap-penalty fluctuations](https://github.com/eliottcassidy2000/math/commit/fba00e2d6d18993f1a4b7966a47a624c8c023303) suggested estimating the bank-size window as well as the peak count. Here the finite multinomial translates that into the explicit quadratic exponent above.

## Replay

Exact dynamic counting versus recursive enumeration on 288 small parameter choices; then five larger exact tables with numerical leading-term and window comparisons. The numerical comparisons are diagnostics, not the asymptotic proof.

```javascript
const assert=x=>{if(!x)throw Error("split check")};
function counts(R,S,L){
  let a=Array.from({length:R+1},()=>Array(S+1).fill(0n));a[0][0]=1n;const T=[1n],L0=BigInt(L);
  for(let t=1;t<=R+S;t++){
    a=a.map((row,i)=>row.map((_,j)=>(i?a[i-1][j]:0n)+(j?a[i][j-1]:0n)+(i&&j?L0*a[i-1][j-1]:0n)));
    T.push(a.flat().reduce((x,y)=>x+y,0n));
  }
  return T;
}
function brute(t,r,s,L){
  if(r<0||s<0)return 0n;
  return !t?1n:brute(t-1,r-1,s,L)+brute(t-1,r,s-1,L)+BigInt(L)*brute(t-1,r-1,s-1,L);
}
function tilt(R,S,L){
 let lo=0,hi=1;
 for(let i=0;i<60;i++){
   const x=(lo+hi)/2,y=(1-x)/(1+L*x);
   if(S*(1-y)<R*(1-x))lo=x;else hi=x;
 }
 const x=(lo+hi)/2,y=(1-x)/(1+L*x),z=L*x*y,t=R/(1-y),u=1-y,v=1-x;
 const lambda=(x*(1-x)*u*u+2*x*y*u*v+y*(1-y)*v*v)/(x*y*z);
 return [t,-R*Math.log(x)-S*Math.log(y)-Math.log(2*Math.PI*t*Math.sqrt(x*y*z)*(1-x)*(1-y)),lambda];
}
function logBig(v){if(!v)return -Infinity;const s=v.toString(),d=Math.min(15,s.length);return Math.log(Number(s.slice(0,d)))+(s.length-d)*Math.log(10);}
let n=0;
for(const L of [1,2,5])for(let r=1;r<=4;r++)for(let s=1;s<=4;s++){
 const T=counts(r,s,L);for(let t=0;t<T.length;t++){assert(T[t]===brute(t,r,s,L));n++;}
}
const rows=[];
for(const [r,s,L] of [[80,80,1],[62,93,3],[112,56,5],[144,72,2],[150,100,1]]){
 const [t,G,lambda]=tilt(r,s,L),T=counts(r,s,L),best=T.reduce((i,w,j)=>w>T[i]?j:i,0);
 const ratio=Math.exp(logBig(T[best])-G),j=Math.round(t+.25*Math.sqrt(t)),u=(j-t)/Math.sqrt(t);
 const gauss=Math.exp(logBig(T[j])-G+.5*u*u*lambda);
 rows.push([r,s,L,best,t,ratio,gauss]);n++;
}
assert(n===293);return rows;
```
