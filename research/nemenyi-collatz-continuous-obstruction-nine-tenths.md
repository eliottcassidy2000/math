# The continuous Collatz obstruction reaches intercept 9/10

For every continuous intercept 0<b≤9/10 and every λ>0, survival is Ω((965907/10⁶)^t), strictly slower than the multiplier rate ρ*. This improves the [7/8 obstruction](./nemenyi-collatz-continuous-obstruction-seven-eighths.md); combined with the [101/100 upper certificate](./lagrange-collatz-continuous-intercept-101-over-100.md), it gives **9/10 < b_crit ≤ 101/100**. This is a fair-bit continuous-envelope result, not integer descent.

Use X=(9/10)A+B and a lower grid above 9/10. Its survival forces A+B/b>1 for all smaller b, since B≥0. Use [Cauchy's 665 geometric marks per octave](https://github.com/eliottcassidy2000/math/blob/c60a607a827fbc07d090124532bdcd405cfaaac2/research/cauchy-collatz-log-rotation-seven-eighths-obstruction.md), now extend the cap to 110 octaves. In scaled units the grid consists of integers representing heights with denominator 2^41. Both affine updates are calculated with BigInt and rounded down, capping at the last grid state. The cutoff test 10x>9·2^41 is exact. Starting at 9/10, one leading odd reaches a lower grid state; for that first comparison the code rounds the starting 9/10 down before applying the odd map, which can only lower the resulting grid state. Grid monotonicity supplies the rest.

Initialize the power iteration with a fractional-power profile times a sine taper across the octave stack. That initializer only proposes weights. The proof uses integer weights on **73,251 states**, and the exact inequality
```
500000(w_even+w_odd) ≥ 965907 w_current
```
everywhere, with zero at the dead state. Minimum slack in the run: **48,277,283,376,179**. Notice that these weights can exceed the exact-integer range of a binary64 float: after converting each individually, the sums and comparisons must be done as BigInt. Iteration of the certified inequality proves the survival bound; the two rational power comparisons at q=61/125 certify that its rate is strictly above ρ*.

```js
function run(bn,bd,J,iters){
const S=2n**41n,Q=665,cut=BigInt(bn)*S/BigInt(bd);
const M=Array.from({length:Q},(_,i)=>BigInt(Math.floor(Number(S)*2**(i/Q))));
const X=[];
for(let j=-1;j<J;j++)for(const y of M){const z=j<0?y>>1n:y<<BigInt(j);if(BigInt(bd)*z>BigInt(bn)*S)X.push(z);}
const n=X.length;
function idx(y){let a=0,b=n;while(a<b){let t=(a+b)>>1;if(X[t]<=y)a=t+1;else b=t;}return a-1;}
const E=Int32Array.from(X,x=>idx(x>>1n)+1),O=Int32Array.from(X,x=>idx((3n*x+S)>>1n)+1);
const start=idx((3n*cut+S)>>1n);
let v=new Float64Array(n+1),w=new Float64Array(n+1);
for(let i=0;i<n;i++){const phase=(i+Q*8)/(n+Q*9);v[i+1]=(Number(X[i])/Number(X[n-1]))**.488077*Math.sin(Math.PI*phase);}
for(let j=0;j<iters;j++){
 let hi=0;
 for(let i=0;i<n;i++){const s=v[E[i]]+v[O[i]];w[i+1]=s;if(s>hi)hi=s;}
 for(let i=1;i<=n;i++)w[i]/=hi;
 const c=v;v=w;w=c;
}
const z=Array.from(v,x=>BigInt(Math.round(x*2**90)));
let min=Infinity, max=0,slack=null;
for(let i=0;i<n;i++){
 const a=z[E[i]]+z[O[i]],b=z[i+1],ratio=Number(a)/(2*Number(b));
 min=Math.min(min,ratio);max=Math.max(max,ratio);
 if(b<=0n)throw Error('zero weight');const d=500000n*a-965907n*b;if(slack===null||slack>d)slack=d;
}
return {bn,bd,J,iters,n,start,min,max,slack:String(slack)};
}
const r=run(9,10,110,11000);
if(r.n!==73251||r.start<0||BigInt(r.slack)<=0n)throw Error("grid");
const Q=1000000000n, U=713012859n, V=1218800250n;
if(2n**61n*U**125n<=Q**125n||2n**61n*V**125n<=3n**61n*Q**125n||
 (U+V)*1000000n>=2n*965907n*Q)throw Error("multiplier comparison");
console.log(r);
```
