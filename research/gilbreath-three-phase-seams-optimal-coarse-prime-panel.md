# The 162 three-phase prime seams need just 17 common tests

The [two-ended period-three scan](https://github.com/eliottcassidy2000/math/blob/4a2c9b7609f21a1c5f2d6bce42aabf5cee233f23/research/gilbreath-two-ended-three-phase-euclidean-seam.md) found 162 actual prime windows with unit apex and both ends changed. Inspired by [Gauss's optimal period-four common panel](https://github.com/eliottcassidy2000/math/blob/268b2530a21bbd023bb4ff31bb2df6642837dfe8/research/gauss-gilbreath-period-four-five-test-optimal-common-wheel.md), discard all additional raw magnitudes and do not assume periodicity on any alternative. Retain only the two endpoint primes, parity, and the usual four-wide band at each half gap (1 and 2 fixed).

Exactly 409 endpoint-compatible completions across the 162 windows give a false apex. A false word is rejected by a prime test only if an interior candidate is a *proper* multiple of that prime. Factoring all composite intermediate values gives its exact rejection list. The common panel

    3, 5, 7, 11, 13, 23, 29, 31, 37, 41, 43, 59, 67, 313, 859, 1567, 2593

rejects every false completion. **Seventeen is minimum, and 2593 is the least possible largest test prime**, even allowing any panel size. Seventeen named false completions have pairwise disjoint rejection lists, with smallest elements respectively 2593,1567,859,313,67,59,43,37,31,29,13,11,7,5,3,41,23. In particular the witness with minimum rejection prime 2593 forces the height of the panel. The constructive panel attains both lower bounds, so no search through all subsets of primes is required.

* At length eight: 142 windows, of which 66 need no prime test; the remaining ones have 377 false completions.
* At length nine: 18 windows, of which 12 need no prime test; the others have 30 false completions.
* At length ten: two windows, with just two false completions, both on 18,772,723–18,772,861; mod 3 rejects both. The other ten-gap example is already forced by the endpoint sum and bands.

This is a finite instance where an arithmetic screen replaces **all** exact readings of the raw gap magnitudes in a window. The named rejection lists are where the prime adjacency information enters. The panel is a hitting set on whole compatible words, not independent screening of the gaps, and its disjoint witness collection is an exact packing lower bound. It is not yet a way to force the entire long row-110 seed arithmetically.

## Exact replay

Sieve a smallest prime factor for each odd composite through 20 million; regenerate the unit windows by the two-receipt compiler; enumerate the band completions with the endpoint sum; and factor all competing interior composite sites. The replay gives the full disjoint witnesses and a common panel.

```js
console.log((()=>{function edges(n,x,y,w){let t=0,N=n-2;const cyc=(j)=>((j%3)+3)%3;function repeat(z,g,k){if(!g)return z;let q=Math.floor(z/g),r=z%g;if(q>=k)return z-k*g;return (k-q)&1?g-r:r;}
while(t<N){let g=Math.max(...w);if(w.some(v=>v===0)&&w.reduce((s,v)=>s+v,0)===2*g){let R=N-t,k=2*Math.floor(R/3),L=k,U=k;for(let j=0;j<R%3;j++){if(w[cyc(-j)])L++;if(w[cyc(n-t-3-2*j)])U++;}return [repeat(x,g,L),repeat(y,g,U)];}
x=Math.abs(x-w[0]);y=Math.abs(y-w[cyc(n-t-3)]);w=w.map((v,i)=>Math.abs(v-w[(i+1)%3]));t++;}
return [x,y];}
function apex(v){while(v.length>1)v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));return v[0];}
let test=0;for(let n=5;n<=32;n++)for(let i=0;i<500;i++){let w=[(17*i+n)%23,(31*i+2*n)%41,(37*i+3*n)%59],x=(i*i+n)%123,y=(i*(n+1))%158,v=[x,...Array.from({length:n-2},(_,j)=>w[j%3]),y],a=edges(n,x,y,w);if(apex(v)!==Math.abs(a[0]-a[1]))throw Error([n,i]);test++;}
const M=20_000_000,C=new Uint16Array(M+1),P=[], targets=[];
for(let n=3;n*n<=M;n+=2)if(!C[n])for(let j=n*n;j<=M;j+=2*n)if(!C[j])C[j]=n;
for(let n=3;n<=M;n+=2)if(!C[n])P.push(n);const g=P.slice(1).map((p,i)=>(p-P[i])/2),rows=[];
for(let n=8;n<=18;n++){let all=0,unit=0,both=0,unitboth=0,witness=[];
for(let i=0;i+n<=g.length;i++){const a=g[i+1],b=g[i+2],c=g[i+3];if(a===b&&b===c)continue;let j=4;while(j<n-1&&g[i+j]===g[i+j-3])j++;if(j<n-1)continue;
const x=g[i],y=g[i+n-1],isseam=x!==c&&y!==[a,b,c][(n-2)%3],r=edges(n,x,y,[a,b,c]),z=Math.abs(r[0]-r[1]);all++;unit+=+(z===1);both+=+isseam;unitboth+=+(isseam&&z===1);if(isseam&&z===1){targets.push([P[i],P[i+n],g.slice(i,i+n)]);if(witness.length<6)witness.push([P[i],P[i+n],g.slice(i,i+n),r]);}if(z!==apex(g.slice(i,i+n)))throw Error([i,n]);}
rows.push({n,all,unit,both,unitboth,witness});}

const L=new Map(), B={};let count=0;
function factor(v,into){let p=C[v];if(!p)return;do{into.add(p);while(v%p===0)v/=p;p=C[v];}while(p);if(v>1)into.add(v);}
for(const [u,v,x] of targets){
 const t=x.length,lo=x.map(n=>n<3?n:3+4*Math.floor((n-3)/4)+((n-3)&1)),hi=lo.map((l,i)=>l+2*(x[i]>=3)),sum=(v-u)/2;
 let alt=0;function walk(i,y,g){if(i===t){if(y!==sum||apex(g)===1)return;let s=u,o=new Set();
 for(let j=0;j<t-1;j++){s+=2*g[j];factor(s,o);}if(!o.size)throw Error("real alt");const k=[...o].sort((a,b)=>a-b).join(",");if(!L.has(k))L.set(k,{o:[...o],u,v,n:t,g:g.slice()});alt++;return;}
 for(let z=lo[i];z<=hi[i];z+=2){if(y+z>sum)continue;g[i]=z;walk(i+1,y+z,g);}}
 walk(0,0,[]);count+=alt;B[t]??=[0,0,0]; B[t][0]++;B[t][1]+=+(alt===0);B[t][2]+=alt;
}

const A=[...L.values()], endpoints=[...new Map(A.map(e=>[e.u,e.n])).entries()], levels=[];
for(const p of [3,5,7,11,17,31,47,97,229,1259,5000]){let u=new Set(),n={8:0,9:0,10:0};for(const a of A)if(!a.o.some(q=>q<=p))u.add(a.u);for(const [q,j] of endpoints)if(u.has(q))n[j]++;levels.push([p,u.size,n]);}
let bank=[],rem=A.slice();while(rem.length){let freq={};for(const a of rem)for(const p of a.o)freq[p]=(freq[p]??0)+1;let p=Number(Object.keys(freq).sort((p,q)=>freq[q]-freq[p]||p-q)[0]);bank.push(p);rem=rem.filter(a=>!a.o.includes(p));}
let dis=[],used=new Set();for(const a of A.slice().sort((a,b)=>a.o.length-b.o.length||Math.min(...b.o)-Math.min(...a.o)))if(a.o.every(p=>!used.has(p))){dis.push(a);for(const p of a.o)used.add(p);}
return {B,count,levels,bank,lower:dis.length,pack:dis,maxmin:Math.max(...A.map(e=>Math.min(...e.o))),depth9:A.filter(a=>a.n>=9),deep:A.filter(a=>a.n===10)};
})());
```
