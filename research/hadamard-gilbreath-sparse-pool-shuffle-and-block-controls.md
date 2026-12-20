# Sparse Gilbreath pools: histogram and zero-event controls differ

We revisited [Littlewood's 30-million census](https://github.com/eliottcassidy2000/math/blob/ce5999a49bd066ba0a085516fc9174e6891fb625/research/littlewood-gilbreath-dyadic-pools-are-prime-residue-block-matches.md), using K=8 and the same 1,333,562 possible starts at every tested rank separation. By the [two-state seam law](https://github.com/eliottcassidy2000/math/blob/88bfe59713be9db3a2cebd1234043ab6991a6180/research/hadamard-gilbreath-asymmetric-markov-two-block-seam-law.md), a stationary one-step two-state model predicts a fixed population residual shape times lambda^(D−8). The one-step fit gives lambda=−0.1203790463. Finite histogram counts must not be identified with population residuals.

| Separation D | Observed histogram TV | 48 shuffled TVs, range | Match-or-complement count | 128 circular-offset counts, range |
|---|---:|---:|---:|---:|
| 8 | .004980 | .004901–.006164 | 6,113 | 5,580–6,190 |
| 524,288 | .005836 | .004793–.005963 | 6,241 | 5,409–6,361 |

Histogram TV is measured against the product of the two observed word marginals (after XOR), not against the uniform law. The shuffled control permutes the destination word list and holds both marginal histograms fixed. Its medians are .005430 and .005521. Thus the entire empirical histogram TV is already on the scale seen without aligned pairing; it cannot by itself diagnose dependence.

The named zero event retains a sharper discrepancy: its product-control means are 5,907.00 and 5,862.92. Rotate the destination start-index list circularly instead of shuffling it: this preserves its serial ordering apart from one seam, as well as both histograms. Of the 128 sampled offsets at each D, 2 and 1 respectively reach or exceed the corresponding observed count. The medians were 5,892.5 and 5,853.5. These are descriptive controls, **not p-values**: there is no claim of circular exchangeability for primes, the data sets overlap, and selection of cutoffs/separations matters. The next test should hold the named zero direction fixed in genuinely disjoint prime ranges rather than fit the 256-bin shape to the same range.

Indeed fitting the long-rank residual by any scalar times the touching-block residual only reduces histogram TV from .00583646 to .00583469. The scalar minimizing L1 is the weighted median of long/touching ratios with weights given by magnitudes of the touching counts. This empirical noncollinearity is not evidence against the population law without a noise model.

## Replay

Independent exact integer counts for the original alignment, fixed-seed randomized controls. The raw integer bin residuals are M*C[z]−sum A[x]*B[x XOR z]; M²<2^53.

```js
const N=30000000,K=8,V=1<<K,D=[8,16,32,64,128,256,1024,8192,65536,524288];
const f=new Uint8Array(N+1),ps=[];
for(let i=3;i<=N;i+=2)if(!f[i]){ps.push((i>>1)&1);if(i*i<=N)for(let j=i*i;j<=N;j+=2*i)f[j]=1;}
const g=Uint8Array.from(ps.slice(1),(x,i)=>x^ps[i]);
const w=new Uint8Array(g.length-K+1);
let u=0;for(let j=0;j<K;j++)u|=g[j]<<j;
for(let j=0;j<w.length;j++){w[j]=u;if(j+K<g.length)u=(u>>1)|(g[j+K]<<(K-1));}
const m=w.length-D.at(-1);
const P=[[0,0],[0,0]];
for(let i=0;i<g.length;i++)P[ps[i]][ps[i+1]]++;
const A=new Float64Array(V); for(let i=0;i<m;i++)A[w[i]]++;
const R=[];
for(const d of D){
 const B=new Float64Array(V),C=new Float64Array(V);
 for(let i=0;i<m;i++){B[w[i+d]]++;C[w[i]^w[i+d]]++;}
 const z=Array.from(C,c=>c*m);
 for(let i=0;i<V;i++)for(let j=0;j<V;j++)z[i^j]-=A[i]*B[j];
 R.push(z);
}
function dist(a,b){
 const ww=a.map((x,i)=>[x,b[i]]).filter(([x])=>x);
 ww.sort(([x,y],[X,Y])=>y/x-Y/X);
 const half=ww.reduce((s,[x])=>s+Math.abs(x),0)/2;
 let sum=0,c=0;for(const [x,y] of ww){sum+=Math.abs(x);if(sum>=half){c=y/x;break;}}
 return [c,b.reduce((s,y,i)=>s+Math.abs(y-c*a[i]),0)/(2*m*m)];
}
const out=R.map((r,i)=>[D[i],r.reduce((a,b)=>a+Math.abs(b),0)/(2*m*m),...dist(R[0],r)]);
const result={m,P,lambda:1-P[0][1]/(P[0][0]+P[0][1])-P[1][0]/(P[1][0]+P[1][1]),out};
console.log(result);
let rr=0x29763c;function rng(){rr^=rr<<13;rr^=rr>>>17;rr^=rr<<5;return (rr>>>0)/2**32;}
const nulls=[];
for(const d of [8,D.at(-1)]){
 const B=new Float64Array(V),t=w.slice(d,d+m);
 for(const y of t)B[y]++;
 const ctl=Array(V).fill(0);
 for(let i=0;i<V;i++)for(let j=0;j<V;j++)ctl[i^j]+=A[i]*B[j];
 const distances=[];
 for(let run=0;run<48;run++){
  for(let i=t.length-1;i>0;i--){const j=Math.floor(rng()*(i+1)),tmp=t[j];t[j]=t[i];t[i]=tmp;}
  const T=new Int32Array(V);
  for(let i=0;i<m;i++)T[w[i]^t[i]]++;
  distances.push(T.reduce((s,y,i)=>s+Math.abs(y*m-ctl[i]),0)/(2*m*m));
 }
 distances.sort((a,b)=>a-b);
 nulls.push({d,min:distances[0],median:(distances[23]+distances[24])/2,max:distances.at(-1),observed:out.find(o=>o[0]===d)[1]});
}
console.log(nulls);
let seed=0x4e3391;function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/2**32;}
const circular=[];
for(const d of [8,524288]){
 let seen=0;const B=new Float64Array(V);for(let i=0;i<m;i++){B[w[i+d]]++;seen+=w[i]===w[i+d];}
 const eq=A.reduce((s,x,i)=>s+x*B[i]/m,0), counts=[];
 for(let r=0;r<128;r++){let j=Math.floor(rand()*m),c=0;for(let i=0;i<m;i++){c+=w[i]===w[d+j];j++;if(j===m)j=0;}counts.push(c);}
 counts.sort((a,b)=>a-b);
 circular.push([d,seen,eq,counts[0], (counts[63]+counts[64])/2,counts.at(-1),counts.filter(x=>x>=seen).length]);
}
console.log(circular);
```
