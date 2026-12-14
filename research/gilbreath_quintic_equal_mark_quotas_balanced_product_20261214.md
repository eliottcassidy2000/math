# Equal mark quotas can still track the balanced quintic wheel

The [one-mark greedy rule](https://github.com/eliottcassidy2000/abstract-structures/commit/9d2575b0fb18fd5f2c8f4ff66afd70fb1f1b3941) tracks the balanced product with one sign per prime, but does not control how often each mark is used. Both controls are compatible if choices may look ahead inside a dyadic block.

Let E be the Bring elliptic quotient and x_p=a_p/(p+1). Write d_p=atanh(x_p). The two [corrected root-triple factors](https://github.com/eliottcassidy2000/math/commit/e601c6d330fb6fc21438eae0650a4529180c1df4) are 1+x_p and 1−x_p, and their product is Q_p=1−x_p². For every prescribed real b there are choices ε_p in {−1,+1} such that
```
Σ_(5<p≤X) ε_p = O_E,b(1)
Σ_(5<p≤X) ε_p d_p = b + O_E,b(X^(-1/2)).
```
Thus the number of each type stays within a constant difference at *every* prefix, while the retained product is its geometric-mean benchmark times exp(b)(1+O_E,b(X^(-1/2))). At every complete dyadic block (move the end back by at most one prime to make the cumulative count even), the quotas are exactly equal. The product has the inherited unconditional sharp main term proportional to 1/sqrt(log X). This does not give an online rule, preselect the type at each prime independently of the traces, or establish the unmarked sharp product.

## Two-coordinate prefix rounding

In an even-sized block with numbers d_i, let fractional signs τ_i∈[−1,1] sum to zero. One can round them to signs ε_i with zero total and with every prefix satisfying
```
|Σ (ε_i−τ_i)| ≤ 4,
|Σ (ε_i−τ_i)d_i| ≤ 4 max_i |d_i|.
```
Start with fractional 0/1 coordinates x_i=(1+τ_i)/2, rounded with the vectors (1,d_i). Scan the coordinates in order. Maintain the exact fractional vector sum of the processed prefix, freezing coordinates on reaching 0 or 1. If three unfrozen coordinates remain, move along a linear dependence of their three vectors until one reaches an endpoint. Keep at most two unfrozen coordinates at every prefix. At the end the sum of x_i is an integer, so a sole fractional coordinate is impossible. If two remain, their sum is 1; round one up and one down. For any earlier prefix, only its at most two unfrozen coordinates can have changed since its sum was exact. This gives bounds 2 and 2 max |d_i| for 0/1 values, or the stated bounds for signs. Exact quotas are arithmetic; exact real magnitudes need not be available from finite-precision software without error control.

## Choosing the fractional correction

Partition the primes into dyadic blocks, ending at the last even cumulative rank below each power of two. A block at scale X has m≍X/log X primes and max |d_i|=O(X^(-1/2)) by Hasse and the prime number theorem. By [Sato–Tate](https://arxiv.org/abs/0912.1054) and subtraction of the asymptotics at the two ends, a fixed positive fraction of its d_i exceed c/√X and a fixed positive fraction are less than −c/√X, with c>0. Match equal numbers of these positive and negative indices, obtaining
```
D = Σ_pairs (d_positive−d_negative) ≫ m/√X.
```
A wanted correction Δ can be made fractionally by putting τ_i=Δ/D on the matched positive side, −Δ/D on the matched negative side, and zero on the unused indices. The cardinality sum is zero. When Δ=O(X^(-1/2)), its total absolute fractional sign budget is O(1), so both prefix sums of this fractional correction already have the desired bounds. Rounding then also controls all prefixes of the block.

For initialization round τ=0 on earlier blocks; the error per block in the weighted sum is O(X^(-1/2)) and those errors are summable over dyadic scales. The running total is therefore bounded. At the first sufficiently large block use Δ=b minus the incoming total, which is bounded and fits since D→∞. The residual is now O(X^(-1/2)) by rounding. From then on each block fits the small-correction regime, and the weighted discrepancy throughout it is O(X^(-1/2)). The finitely many earlier prefix deviations do not affect the eventual bound; the exact type quotas hold on every complete block. This proves the asserted control for all real X.

This is a second constraint on the [marked elliptic readout](https://github.com/eliottcassidy2000/abstract-structures/commit/594da3099731e6c4421ca30777b1b1954e5eb512), independent of the recent compact sign criterion. The genuine loss relative to the greedy scalar control is block lookahead, not a worse asymptotic error.

## Finite numerical control
Directly counted all 1,226 traces through 9,973 on y²=x³+25x²+200x+400. The replay uses floating-point logs and movement for the finite check only. It keeps exact equal quotas among the 11 completed batches, and the largest absolute difference between the two type counts anywhere in this run is 4. At 9,973 the log discrepancy from the geometric mean is about 0.024794. The last finite batch is truncated by the sample rather than ending at its next power of two.
```js
function roundSigned(tau,d){
 const x=tau.map(z=>(z+1)/2),live=[];
 for(let i=0;i<x.length;i++){
  if(x[i]>1e-10&&x[i]<1-1e-10)live.push(i);
  if(live.length<3)continue;
  const [a,b,c]=live;
  let u=[d[b]-d[c],d[c]-d[a],d[a]-d[b]];
  if(u.every(v=>v===0))u=[1,-1,0];
  let T=Infinity,which=-1;
  for(let j=0;j<3;j++)if(u[j]){
   const t=((u[j]>0?1:0)-x[live[j]])/u[j];
   if(t<T){T=t;which=j;}
  }
  for(let j=0;j<3;j++)x[live[j]]+=T*u[j];
  x[live[which]]=u[which]>0?1:0;
  for(let j=live.length-1;j>=0;j--)if(x[live[j]]<1e-10||x[live[j]]>1-1e-10){x[live[j]]=Math.round(x[live[j]]);live.splice(j,1);}
 }
 if(live.length===2){x[live[0]]=0;x[live[1]]=1;}
 if(live.length===1)throw Error("integral sum");
 let err=0,weighted=0,M=Math.max(...d.map(Math.abs));
 for(let i=0;i<x.length;i++){
  err+=2*x[i]-1-tau[i];weighted+=(2*x[i]-1-tau[i])*d[i];
  if(Math.abs(err)>4+1e-8||Math.abs(weighted)>4*M+1e-8)throw Error("prefix");
 }
 if(x.reduce((u,v)=>u+v,0)*2!==x.length)throw Error("quota");
 return x.map(v=>2*v-1);
}
const N=9973,S=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!S[p]){if(p>5)P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=p)S[k]=1;}
function trace(p){
 const sq=new Uint8Array(p);for(let y=1;y<p;y++)sq[(y*y)%p]=1;
 let a=0;for(let x=0;x<p;x++){const y=((x*x%p)*x+25*x*x+200*x+400)%p;a-=y>0?(sq[y]?1:-1):0;}
 return a;
}
let l=0,dis=0,quota=0,traceCount=0,examples=[];
for(let X=16;l<P.length;X*=2){
 let r=P.findIndex(p=>p>X);if(r<0)r=P.length;r-=r%2;if(r===l)continue;
 const d=P.slice(l,r).map(p=>Math.atanh(trace(p)/(p+1))),M=Math.max(...d.map(Math.abs));
 const A=[],B=[],t=d.map(()=>0);
 for(let i=0;i<d.length;i++){if(d[i]>0)A.push(i);if(d[i]<0)B.push(i);}
 const n=Math.min(A.length,B.length);let W=0;
 for(let j=0;j<n;j++)W+=d[A[j]]-d[B[j]];
 const c=W?Math.max(-1,Math.min(1,-dis/W)):0;
 for(let j=0;j<n;j++){t[A[j]]=c;t[B[j]]=-c;}
 const eps=roundSigned(t,d);let peak=0;
 for(let i=0;i<d.length;i++){dis+=eps[i]*d[i];quota+=eps[i];peak=Math.max(peak,Math.abs(quota));traceCount++;}
 if(quota||((!W||Math.abs(c)<1-1e-9)&&Math.abs(dis)>4*M+1e-8&&W))throw Error("endpoint");
 examples.push([P[r-1],d.length,peak,dis]);l=r;
}
console.log({traceCount,examples});
```
