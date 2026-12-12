# A random nearest completion has macroscopic sign runs

[The Catalan gate fibers](./heraclitus_near_regular_gate_fibers_catalan_run_product_20261212.md) weight a target by its admissible source walks. [Weil's exact run-count law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056864692629) puts the number of runs at scale \(\sqrt k\). What does the geometry look like at that typical scale? In contrast to the [archived fixed-size deletion masks with interior norm bands](https://github.com/eliottcassidy2000/math/commit/4fd4905882a84eb04b621b1c42507586acbd077a), where longest runs are logarithmic, the gated word has runs that occupy a positive fraction of its length.

Take a uniform source on \(2k\) vertices in the even-height chart, or a uniform unmarked source class. Let \(J\) count the equal-sign runs of its nearest completion in a twisted window cut at a sign change. Let \(M\) be its longest run. Suppose we condition on odd \(J=j\) with \(j/\sqrt k\to x>0\). For any \(a\in[1/2,1)\),
\[
 \lim\Pr(M>ak\mid J=j)
 =\frac{x}{\sqrt\pi}\int_a^1
    \frac{\exp(x^2-x^2/(1-y))}{[y(1-y)]^{3/2}}\,dy.
\]
There can be only one such run. In particular near \(j=\sqrt k\), the limiting probability that one constant-sign run holds *over half the completion* is about 0.25781.

**Reduction to an exact Catalan composition.** After uniformly marking a run boundary, the ordered lengths have weights proportional to \(\prod \operatorname{Cat}_{\ell}\) on positive compositions of \(k\) into \(j\) parts; the \(2k\) choices of marked cut and first sign are the same for each composition. Equivalently take independent positive lengths with mass \(p_\ell=4^{-\ell}\operatorname{Cat}_\ell\) and condition their sum to be \(k\). This is a probability distribution since the Catalan series at \(1/4\) has value 2, and the constant term is 1. If \(D(N,v)\) is the unrestricted sum probability for \(v\) such lengths, Lagrange inversion gives
\[
 D(N,v)=4^{-N}\frac{v}{N}\binom{2N}{N-v},\qquad N\ge v\ge1.
\]
Thus for \(a\ge1/2\) the exact marked tail is \(j\sum_{\ell>ak}p_\ell D(k-\ell,j-1)/D(k,j)\) (for \(j=1\), take \(D(N,0)=1_{N=0}\)).

**Scaling.** Stirling's estimate with \(j/\sqrt{k}\to x\) gives \(D(k,j)\sim x e^{-x^2}/(\sqrt\pi k)\). Uniformly when \(y=\ell/k\) stays in a closed subinterval of \((0,1)\), we have \(p_\ell\sim(\sqrt\pi\,\ell^{3/2})^{-1}\) and the residual ratio tends to \((1-y)^{-3/2}\exp(x^2-x^2/(1-y))\). The integrand follows by a Riemann sum. To control the endpoint use
\[
 4^{-N}\binom{2N}{N-v}
 \le C N^{-1/2}\exp(-v^2/(2N)),
\]
which follows from the central binomial bound and the product of \(v\) terms \((N-i)/(N+i+1)\) for \(0\le i<v\). For \(N<v\) the count is zero. This yields an integrable envelope near \(y=1\), of form \(C_x(1-y)^{-3/2}\exp(-c_x/(1-y))\), justifying the full limit. In the unmarked case every nontrivial Burnside contribution comes from an odd repetition of order at least three, with at most \(2k/3\) source bits. These contributions are exponentially negligible compared to the central marked count of order \(4^k/\sqrt{k}\) at \(j\sim x\sqrt{k}\). The argument applies both to the numerator and denominator of the conditional tail.

For a finer law below half the board, the same finite method gives factorial moments: prescribing \(r\) ordered distinct lengths multiplies \(\prod_i p_{\ell_i}\,D(k-\sum_i\ell_i,j-r)/D(k,j)\) by \(j(j-1)\cdots(j-r+1)\). For any fixed positive lower size threshold, only a bounded number of runs can exceed it, so finite inclusion–exclusion applied to those moments gives the full longest-run law.

## Replay

The first check enumerates 43,690 marked sources through order 16 and verifies Weil's exact run bins and their unmarked counts. The second evaluates the exact conditional giant-run probability, approaching 0.25781 as \(j/\sqrt k\to1\).

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const rot=(x,k)=>(x>>>1)|((1-(x&1))<<(k-1));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function can(x,k){let v=x;for(let i=0;i<2*k;i++,x=rot(x,k))v=Math.min(v,x);return v;}
function C(n,k){let z=1;for(let j=1;j<=k;j++)z=z*(n-j+1)/j;return Math.round(z);}
let total=0,bins=0;
for(let k=1;k<=8;k++){
 const count=Array(k+1).fill(0),orbs=Array.from(count,()=>new Set());
 for(let s=0;s<1<<(2*k);s++)if(!((pop(s)-k)&1)){
  let u=k-pop(s),b=[];
  for(let j=0;j<k;j++){u+=2*(s>>(2*j)&1)-1;b.push(u>0);u+=2*(s>>(2*j+1)&1)-1;}
  let v=Number(b[0]===b[k-1]);for(let j=1;j<k;j++)v+=b[j-1]!==b[j];
  count[v]++;orbs[v].add(can(s,2*k));total++;
 }
 for(let v=1;v<=k;v+=2){
  if(count[v]!==2*C(2*k,k-v))throw Error('marked');
  let sum=0;
  for(let j=0;j<2*k;j++){let d=2*k/gcd(2*k,j);if(d%2&&k%d===0&&v%d===0)sum+=2*C(2*k/d,(k-v)/d);}
  if(orbs[v].size*2*k!==sum)throw Error('unmarked');bins++;
 }
}
console.log({total,bins});

for(const k of [401,1601,6401]){
 const j=2*Math.floor(Math.sqrt(k)/2)+1;
 // d(N,v) = probability a sum of v Catalan runs is N, from ballot numbers
 const F=[0];for(let i=1;i<=2*k;i++)F[i]=F[i-1]+Math.log(i);
 const logP=(n,v)=>n<v?-Infinity:Math.log(v/n)+F[2*n]-F[n-v]-F[n+v]-n*Math.log(4);
 const logCat=l=>F[2*l]-2*F[l]-Math.log(l+1)-l*Math.log(4);
 let mass=0;
 for(let l=Math.floor(k/2)+1;l<k;l++)mass+=Math.exp(Math.log(j)+logCat(l)+logP(k-l,j-1)-logP(k,j));
 console.log({k,j,mass});
 if(k===6401&&Math.abs(mass-.2578083)>.015)throw Error('macroscopic mass');
}
```
