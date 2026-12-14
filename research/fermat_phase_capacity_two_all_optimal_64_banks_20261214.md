# Complete census: the 64 windows are all optimal six-hole Fermat banks

At 274177, correct 68,359 wrong replies and one flagged erasure, using fixed distinct slots. **There are exactly 64 minimum-cardinality banks which keep all twelve marked slots.** The result holds for both the quotient and all 64 local phases. Equivalently, the [sliding windows](https://github.com/eliottcassidy2000/math/blob/9669533f0e42eb2ca60bd0d85f132050b769e8cf/research/fermat_phase_capacity_two_64_cycle_exchange_20261214.md) are all six-nonzero-omission solutions, not just one component or the all-weight-18 layer. Every solution also omits the constant slot zero for free. The prior seven-hole obstruction proves optimality of omitting six nonzero slots plus zero. The critical lag-14 capacity is two; the full bank has a gap of 36 to every other lag, so checking the critical edges suffices. See the [optimality and distance replay](https://github.com/eliottcassidy2000/math/blob/ae653f3651941c0b168ea7422e39c9e745b78504/research/fermat_phase_capacity_two_exact_six_omissions_20261214.md).

## An orbit anchor for every possible optimum

The 64 critical edges have total capacity 128. Every nonconstant raw cut has even weight at least 18, as verified directly. Any six-set has a lightest cut of weight 18 or 20, since six cuts of weight at least 22 already cost 132. Multiplication by 1024 rotates the phase word by five and preserves all constraints. There are two orbits of weight-18 slots, with representatives 166862 and 175224, and eight orbits of weight-20 slots, represented by 353, 793, 3517, 3871, 4566, 5014, 9846, 10015. Thus ten anchored finite searches cover *all* feasible six-sets, without assuming a second slot in the known component or a pre-existing low-weight layer.

For an anchor of weight w, the other five weights are at least w, so the individual upper limit for any candidate is 128−5w. Maintain two bitsets for already used and saturated edges, and reject a slot that hits a saturated edge. Sorted weights allow a further residual budget prune at each decision. At either weight-18 anchor the replay returns exactly three completions, all windows. At all eight weight-20 anchors it returns none. No protected-slot filter is used in this upper census. The 128-slot window union avoids every protected slot, so all 64 witnesses are legal in the marked problem too.

## Exchange at every radius

Because the windows are disjoint at cyclic separation at least three and share respectively two or one packets at separation one or two, the entire reconfiguration graph is:
- Radius one: 64 isolates.
- Radius two or three: the cycle on 64 vertices.
- Radius four or five: the square of that cycle (diameter 16).
- Radius six: the complete graph.

This gives an exact example where optimization and a *path through optimal solutions* have different geometries. Ambient replacement distance is at most six, while insisting on a two-slot exchange requires up to 32 steps. This is a finite phase-reading result, not a primality test or a general statement about Fermat primes.

## Standalone exhaustive JavaScript

```js
const p=274177; function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const cols=new Uint32Array(2*p),bits=(k,i)=>cols[2*k+(i>>>5)]>>>(i%32)&1;
for(let i=0;i<64;i++){const n=i+8,a=pow(2,pow(2,n-1,128),p),C=pow(2,2*n+3,p),F=(a*a+1)%p;for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x%p-F+p)%p])cols[2*k+(i>>>5)]|=1<<(i%32);x+=C;if(x>=p)x-=p;}}

const X=new Uint32Array(p),Y=new Uint32Array(p),J=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026], K=new Set(J);
for(let k=0;k<p;k++){const a=cols[2*k],b=cols[2*k+1];X[k]=a^(a>>>14|b<<18);Y[k]=b^(b>>>14|a<<18);}
function assert(t){if(!t)throw Error("certificate");}
function order(A){return A.slice().sort((a,b)=>a-b);}
const s=1024, seed=[166862,175224],P=[seed];
for(let j=1;j<64;j++)P.push(P[j-1].map(k=>k*s%p));
assert(P[63].map(k=>k*s%p).join()===seed.join());
assert(new Set(P.flat()).size===128&&P.flat().every(k=>!K.has(k)));
const R=i=>order([...P[(i+64)%64],...P[(i+65)%64],...P[(i+66)%64]]);
const A=R(0),B=R(1),C=R(-1);assert(A.join()==="54417,65077,77129,117618,166862,175224");
for(let i=0;i<64;i++)for(let k=0;k<p;k++)if(i===0||i===17)assert(bits(k*s%p,i)===bits(k,(i+5)%64));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const plus=new Uint8Array(p);for(let k=1;k<p;k++)plus[k]=pop(X[k])+pop(Y[k]);
const sorted=Array.from({length:p-1},(_,i)=>i+1).filter(k=>plus[k]<=38).sort((a,b)=>plus[a]-plus[b]||a-b);
const orbits=new Map(Array.from({length:64},(_,i)=>[R(i).join(),i])), found=new Set(),out=[];

assert(plus.slice(1).every(w=>w>=18&&w%2===0));
const O=[];const reps=[],seen20=new Set(),seen18=new Set();for(const root of [166862,175224]){let u=root;for(let i=0;i<64;i++,u=u*1024%p){assert(plus[u]===18&&!seen18.has(u));seen18.add(u);}assert(u===root);}
assert(plus.reduce((s,w)=>s+(w===18),0)===128);for(const k of sorted)if(plus[k]===20&&!seen20.has(k)){reps.push(k);let u=k;for(let i=0;i<64;i++,u=u*1024%p){assert(plus[u]===20);seen20.add(u);}assert(u===k);}
assert(reps.length===8&&seen20.size===512);
for(const singleton of [166862,175224,...reps]){
const w0=plus[singleton],core=[singleton],L=sorted.filter(k=>k!==singleton&&plus[k]>=w0&&plus[k]<=128-5*w0),n=L.length,work=Array.from({length:5},()=>new Uint32Array(n));work[0].set(L);
const z=[0,0,0,0,0], nodes=[0,0,0,0,0]; let exceeded=false;
function go(len,d,a,b,x,y,left){const B=work[d],r=5-d;
for(let l=0;l<len;l++){const k=B[l],w=plus[k];if(r*w>left)break;nodes[d]++;const u=X[k],v=Y[k];z[d]=k;
if(r===1){const id=order([...core,...z]).join();if(!orbits.has(id))return id;continue;}
const nx=x|(a&u),ny=y|(b&v),N=work[d+1];let m=0;for(let t=l+1;t<len;t++){const q=B[t];if(plus[q]*(r-1)>left-w)break;if(!(nx&X[q])&&!(ny&Y[q]))N[m++]=q;}
if(m>=r-1){const T=go(m,d+1,a|u,b|v,nx,ny,left-w);if(T)return T;if(exceeded)return null;}}
return null;}
const ans=go(n,0,X[singleton],Y[singleton],0,0,128-w0);O.push({singleton,ans,nodes,exceeded});
}
assert(O.every((x,i)=>x.ans===null&&!x.exceeded&&x.nodes[4]===(i<2?3:0)));
return O;
```
