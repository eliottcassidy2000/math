# Exact residual uncertainty of the linked-wheel seed

[Euler’s full-tape query analysis](https://github.com/eliottcassidy2000/math/blob/07a00b5882a201663e71614ff7c8b1db8f48d65b/research/euler-gilbreath-linked-wheel-full-tape-read-budget.md) counts optimal named reads when a wheel still permits many tapes. Extend the same model to three zero-magnitude-query seed proofs: [the 18-prime panel](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md), [1021 plus 1223](https://github.com/eliottcassidy2000/math/blob/94f96efa0865e38d67573dac67d691c97906625c/research/shannon-gilbreath-row110-zero-exact-reads-linked-wheel-1223.md), and [all primes through 1223](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md). Keep bands, parity, and starting prime 3; no last prime is read. In every column here the wheel alone forces the last position to be 3,681,151.

| Wheel panel | Exact number of viable raw tapes | Ambiguous individual gaps | Worst-case named gap reads for the full tape, adaptive / fixed | Maximum raw Hamming distance from the actual tape |
|---|---:|---:|---:|---:|
| Odd primes ≤47 | 2^10285 · 3^1586 · 5^113 · 7^13 · 17 | 25,917 | 13,955 / 13,956 | 24,082 |
| Odd primes ≤1021 | 2^853 · 3^15 | 1,751 | 883 / 883 | 1,736 |
| Odd primes ≤1021 plus 1223 | 2^839 · 3^15 | 1,723 | 869 / 869 | 1,708 |
| Odd primes ≤1223 | 2^476 · 3^7 | 973 | 490 / 490 | 966 |
| Odd primes ≤47 plus 67, 71, 761, 1223 | 2^9787 · 3^1376 · 5^94 · 7^12 | 24,190 | **12,955 / 12,955** | **22,606** |

Thus the 18-test seed certificate gives a single integer seed even though **12,220 unrestricted yes/no bits** are needed to distinguish all its feasible input tapes in the worst case (and more when queries must name a gap). There is a wheel-compatible tape differing from the genuine one in 22,606 exact gap magnitudes, with the very same seed. This is an observation-model distinction, not uncertainty about which primes are real.

**Counting and distance proof.** Propagate reachable prime positions forward and keep just edges having a terminal continuation. A singleton position is shared by every path and cuts the choice space as an exact Cartesian product. For each segment enumerate its gap words. Count viable raw words by multiplying the segment sizes: a raw word determines all its positions, hence no two graph paths with the same word are overcounted. If the segment's distance polynomial is the sum of z^(number of changed gaps) over its words, the full distance polynomial is their product. Every segment can independently attain its largest distance, so the largest global distance is the sum of those segment degrees. Ambiguity of a given coordinate is tested within its segment. The query costs add by Euler's product adversary; for a local factor, direct enumeration of fixed projections and the binary minimax recurrence returns its exact two costs.

For example the distance polynomial at 1021 plus 1223 is (1+z²)^839 (1+2z²)^15. Its cost is 839+2·15 in either model: one query identifies a two-word factor and two identify any three distinct binary words (split a singleton, then distinguish the other two). At 1223 the polynomial is (1+z²)^476 (1+2z²)^7. The sparse panel has 17 distinct factor shapes, returned by the replay; its 12,955 costs agree despite the one-query adaptive gain that occurs at 47 alone.

```js

const N=262144,P=[],F=new Uint8Array(3700000);
for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1}
const a=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=a.map(x=>x<3?x:x-((x-3)&2)),alt=a.map(x=>+(x>=3));
function run(panel){
const ok=new Uint8Array(5000000).fill(1);for(let p of P)if(p!==2&&panel(p))for(let j=p+p;j<ok.length;j+=p)ok[j]=0;
const lay=[[3]],ed=[];
for(let i=0;i<N;i++){let W=[],E=[];for(let u of lay[i])for(let b=0;b<=alt[i];b++){let v=u+2*(lo[i]+2*b);if(ok[v]){if(!W.includes(v))W.push(v);E.push([u,v,b]);}}if(!W.length)throw Error("none");lay.push(W);ed.push(E);}
for(let i=N-1;i>=0;i--){ed[i]=ed[i].filter(e=>lay[i+1].includes(e[1]));lay[i]=[...new Set(ed[i].map(e=>e[0]))];}
let last=0,hist={},bubbles=[], terminal=lay[N].length;
for(let i=1;i<=N;i++)if(lay[i].length===1){let w=i-last;if(w>1){bubbles.push([last,i]);hist[w]=(hist[w]??0)+1;}last=i;}
return {hist,bubbles,terminal,last,lay,ed};
}

function entropy(name,panel){
 const {lay,ed,bubbles,terminal,last}=run(panel);
 let exponents={},ambiguous=0,mean=0,variance=0,ph=0,maxAlt=0;
 if(terminal!==1)return {name,terminal:lay[N],last,maxWidth:lay.reduce((n,x)=>Math.max(n,x.length),0)};
 const distanceFactors={};
 for(const [s,t] of bubbles){
  let V=[[lay[s][0],0n,0]];
  for(let j=s;j<t;j++){const Q=[];for(const [u,w,h] of V)for(const [p,v,b] of ed[j])if(u===p){const s0=(a[j]-lo[j])/2;Q.push([v,w|(BigInt(b)<<BigInt(j-s)),h+(b!==s0?1:0)]);}V=Q;}
  const k=V.length;let n=k;
  for(let f=2;f<=n;f++)while(n%f===0){n/=f;exponents[f]=(exponents[f]??0)+1;}
  let agree=V[0][1], diff=0n;const C=[];
  for(const [,w,h] of V){diff|=w^agree;C[h]=(C[h]??0)+1;}
  for(let x=diff;x;x&=x-1n)ambiguous++;
  for(let r=0;r<C.length;r++)C[r]??=0;
  const key=C.join(",");distanceFactors[key]=(distanceFactors[key]??0)+1;
 }
 let count=1n;
 for(const [p,e] of Object.entries(exponents))count*=BigInt(p)**BigInt(e);
 for(const [key,f] of Object.entries(distanceFactors)){const c=key.split(",").map(Number),n=c.reduce((a,b)=>a+b,0),m=c.reduce((s,x,i)=>s+i*x,0)/n,v=c.reduce((s,x,i)=>s+(i-m)**2*x,0)/n;mean+=f*m;variance+=f*v;maxAlt+=f*(c.length-1);ph+=f;}
 return {name,terminal:lay[N],bubbleCount:ph,exponents,infoBits:(count-1n).toString(2).length,ambiguous,mean,variance,maxAlt,distanceFactors};
}

function costs(panel){
 const {lay,ed,bubbles}=run(panel);let fix=0,adaptive=0,gain=[];
 for(const [s,t] of bubbles){
  let V=[[lay[s][0],0]];for(let j=s;j<t;j++){const Q=[];for(const [u,w] of V)for(const [p,v,b] of ed[j])if(u===p)Q.push([v,w|(b<<(j-s))]);V=Q;}
  const W=V.map(x=>x[1]),n=t-s;if(n>21)throw Error("width");
  let f=n;
  for(let m=0;m<1<<n;m++){let r=0;for(let v=m;v;v&=v-1)r++;if(r>=f)continue;if(new Set(W.map(w=>w&m)).size===W.length)f=r;}
  const go=W=>{if(W.length<=1)return 0;let r=n;
   for(let i=0;i<n;i++){const A=W.filter(x=>!(x>>i&1)),B=W.filter(x=>x>>i&1);if(A.length&&B.length)r=Math.min(r,1+Math.max(go(A),go(B)));}return r;};
  const a=go(W);fix+=f;adaptive+=a;if(a<f)gain.push([s,t,f,a,W]);
 }
 return {fix,adaptive,gain};
}
const sparse=p=>p<=47||[67,71,761,1223].includes(p);
const S=entropy("sparse18",sparse), C=costs(sparse);
if(S.infoBits!==12220||S.ambiguous!==24190||S.maxAlt!==22606||C.fix!==12955||C.adaptive!==12955)throw Error(JSON.stringify([S,C]));
console.log(S,C,entropy("1021+1223",p=>p<=1021||p===1223),entropy("1223",p=>p<=1223));
```

The row-110 facts come from the linked finite seed certificates above; this count does not reprove those certificates or show indefinite renewal.
