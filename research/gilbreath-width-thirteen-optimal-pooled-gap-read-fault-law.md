# Width-thirteen Gilbreath: sharp fault budgets for pooled gap reads

In the wheel model, a pinned width-thirteen four-gram record is given and the target is the first local failure of the leading one. A **pool** returns an exact unweighted sum over a fixed subset of the five hidden gaps (5–9), or one bit by comparing that sum to a threshold chosen from the record. Assume faults affect individual pool reports, not a shared underlying gap reused in several pools. An erased report is flagged; a wrong report is arbitrary. The subset and its complement count as the **same** sensor, because the inventory fixes the total across the five gaps. Count no repeated sensors. This contrasts with [named individual slots and pair comparisons](https://github.com/eliottcassidy2000/math/blob/867acca633a31989d9ba1145d10c37864f799a6f/research/gilbreath-width-thirteen-sharp-fixed-erasure-slots.md), and with the distinct [folded sign channel](https://github.com/eliottcassidy2000/math/blob/7955d87e54c8dcf3ddebe9cad34d36644bc95089/research/fermat-gilbreath-width-thirteen-sharp-fold-depth-under-noisy-comparisons.md).

| Fault budget | Arbitrary unweighted pools | Contiguous interval sums only |
|---|---:|---:|
| Clean | 1 | 1 |
| One flagged erasure | 2 | 3 |
| One wrong report | 4 | 5 |
| One wrong report plus one erasure | 5 | 7 |
| Two wrong reports | 7 | Impossible |

## Exact criterion for any fixed bank

Take the unique representative of each pool that excludes gap 9. There are 15 nonempty subsets of gaps 5–8. For a bank B, let n_i count how many of its pools contain gap i. Its minimum number of disagreements across different failure depths is **min(n_5,n_7,n_8)**. This also applies to threshold bits if the thresholds may depend on the record: a depth-ambiguous record has [exactly two viable reconstructions](https://github.com/eliottcassidy2000/math/blob/4a85f5a0c0a14ac575bfedff18b118123d0a8be3/research/gilbreath-fourgram-one-adaptive-signed-comparison.md), so choose a separator at each sum where the two predictions disagree.

The upper limit on distance comes from three literal common-start pairs, each swapping one of gaps 5,7,8 with gap 9. The sharp part in the other direction is that every possible pair of opposite depths separates **all** pools in at least one of those three swap families. Pool cancellations between several changed entries could have invalidated it. The exact audit in the replay rules them out: start from the 12 first-hit templates (allowing separate starts); within the hidden block only one label can remain numerically free. Each pool difference is affine in it, so only positive integral roots need individual checking. A remaining tail is either constrained by a live right-edge fold, or tested by independent wheel residues if the prefixes already differ in depth. Any generic value has the same support outside the affine roots. All eight resulting support masks contain at least one entire swap family. The three sharp witnesses are checked directly. This is a special property of the width-thirteen arithmetic, not a general fact about sums of permuted entries.

## Optimizing the bank

On the three distinguished positions 5,7,8, arbitrary pools realize every nonempty subset **twice** (the two choices of whether to include gap 6); the one remaining pool sees only gap 6. So the sum n_5+n_7+n_8 is maximized by taking the two weight-three pools, then the six weight-two pools, then the six weight-one pools. Taking doubles and singles in repeating balanced rounds attains the floor of one third of that sum at every budget. Thus the optimal distances for 0–15 reads are
```
0,1,2,2,3,4,4,5,6,6,6,7,7,7,8,8.
```
For one erasure the unique two-pool bank is {5,7,8} and {5,6,7,8} (or their complementary sets). For one wrong report, add {5,7} and {5,8} to those two. This is an example of the [physical-versus-programmable checks distinction](https://github.com/eliottcassidy2000/numerology/blob/cb5a2ea61bc2b95355a388d4ab527a3eaafc1bf1/24/hurwitz-frame-cauchy-optimal-arbitrary-fault-budget.md): overlapping additive sums are new sensors, not extra guarantees already present in raw comparisons.

If only contiguous sums are permitted, complementary suffixes can be represented as prefixes; the resulting 10 representatives are precisely the nonempty intervals in gaps 5–8. The same min formula gives distances
```
0,1,1,2,2,3,3,4,4,4,4.
```
These sums are physical endpoint distances (after multiplying by 2). Their guarantee is for a corrupt **distance report**, not a corrupt endpoint reused by multiple reports. To tolerate e wrong reports and s erasures, the distance must exceed 2e+s; this follows by comparing the two possible transcripts and is sharp even when there are only two.

This is a coded-reading result on positive integer wheel-admissible tapes, not an actual consecutive-prime example or proof of Gilbreath.

```js
function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}

function shape(w){
 const k=4,idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k),out=new Map();
 for(const h of perm(H)){
  const B=idx.slice();for(let i=0;i<H.length;i++) B[H[i]]=h[i];
  const D=idx.slice(0,w-k+1).filter(l=>B.slice(l,l+k).some((x,i)=>x!==l+i));
  if(!D.length)continue;
  function step(i,mask,parent){
   if(i===D.length){
    const M=new Map(),A=parent.map(x=>{if(!M.has(x))M.set(x,M.size);return M.get(x);}),C=B.map(j=>A[j]);
    if(A.every((x,i)=>x===C[i]))return;
    out.set(A.join(",")+"|"+C.join(","),[A,C,M.size]);return;
   }
   for(let j=0;j<D.length;j++)if(!(mask&(1<<j))){
    const q=parent.slice();let ok=true;
    for(let t=0;t<k;t++){
      const a=q[D[i]+t],b=q[B[D[j]+t]];
      if(a===b)continue;
      if(a<4&&b<4){ok=false;break;}
      const x=Math.min(a,b),y=Math.max(a,b);
      for(let z=0;z<w;z++)if(q[z]===y)q[z]=x;
    }
    if(ok)step(i+1,mask|(1<<j),q);
   }
  }step(0,0,idx);
 }
 return [...out.values()];
}
function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}

const all=shape(13), P={};
for(const joint of [false,true])for(const v of [6,8])P[joint+":"+v]=all.filter(a=>[3,5].every(p=>ad(...a,p,[1,2,4,v].map(t=>t%p),joint)));
function admit(A,B,p,V,mode,eq){
 let R=V.map(v=>v===null?null:v%p);
 function mask(a){let s=0,m=1;for(const i of a){s=(s+R[i])%p;m|=1<<s;}return m;}
 function g(i){
  if(i===R.length){const a=mask(A),b=mask(B),f=(1<<p)-1;if(eq&&!A.every((j,k)=>R[j]===R[B[k]]))return false;return mode?(a|b)!==f:a!==f&&b!==f;}
  if(R[i]!==null)return g(i+1);
  for(let z=0;z<p;z++){R[i]=z;if(g(i+1)){R[i]=null;return true;}} R[i]=null;return false;
 }
 return g(0);
}
function pref(k,w){let a=[[1,2,4,w]];for(let n=4;n<k;n++)a=a.flatMap(q=>ex(q).map(x=>[...q,x]));return a;}
const R={};
for(const mode of [false,true])for(const w of [6,8]){
 let out=[];
 for(const [A,B,k] of P[mode+":"+w]){
  for(let j=4;j<9;j++){if(A[j]===B[j])continue;
   for(const a of pref(j+1,w)){
    const V=Array(k).fill(null);let ok=true;
    for(let i=0;i<=j;i++){const h=A[i];if(V[h]!==null&&V[h]!==a[i]){ok=false;break;}V[h]=a[i];}
    if(!ok||A.slice(0,j).some((x,i)=>V[B[i]]!==null&&V[B[i]]!==V[x]))continue;
    for(let i=0;i<j;i++)V[B[i]]=V[A[i]];
    if(V[B[j]]===V[A[j]])continue;
    if(![3,5,7,11,13,17,19,23].every(p=>admit(A,B,p,V,mode,false)))continue;
    const m=A.slice(4,9).reduce((s,x,i)=>s+(x!==B[i+4]?1<<i:0),0);
    out.push([m,A,B,V,j,admit(A,B,5,V,mode,true)]);
   }
   // Larger first separation is possible only when all these earlier pairs are equal,
   // already imposed by the literal equalities through j−1.
  }
 }
 R[mode+":"+w]=out;
}


const sensors=Array.from({length:15},(_,i)=>i+1); // sum cuts containing slots from 5..8, no slot 9
function signmask(a,b) {let out=0;for(let c of sensors){let d=0;for(let j=0;j<4;j++)if(c>>j&1)d+=a[j+4]-b[j+4];if(d)out|=1<<(c-1);}return out;}
const primes=[3,5,7,11,13,17,19,23];
function fs(w){let n=0;while(w.length&&w[0]===1){n++;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return n;}
function ex(w){let r=[];while(w.length){r.push(w.at(-1));w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}let s=[1];for(const v of r.reverse())s=[...new Set(s.flatMap(x=>[v+x,...(v>=x?[v-x]:[])]))];return s.filter(x=>x>0);}
function pairs(A,B,t,V){const q=i=>V[i]??(i===5?t:0);return [A.slice(0,12).map(q),B.slice(0,12).map(q)];}
function ck(a,b,z,p,joint){const f=w=>{let x=0,S=[];for(const u of [0,...w,z]){x=(x+u)%p;S.push(x);}return S;};const A=f(a),B=f(b);return joint?new Set(A.concat(B)).size<p:[A,B].every(w=>new Set(w).size<p);}
function cv(a,b,z,joint){return primes.every(p=>ck(a,b,z,p,joint));}
function find(a,b,joint){
 const d=fs(a),e=fs(b);
 if(d===e){
  if(d<12)return null;
  return [...new Set(ex(a).concat(ex(b)))].find(z=>cv(a,b,z,joint)&&fs([...a,z])!==fs([...b,z]))??null;
 }
 // If the prefixes already differ, an independent CRT tail is exact.
 let z=0,M=1;
 for(const p of primes){const r=Array.from({length:p},(_,c)=>c).find(c=>ck(a,b,c,p,joint));if(r===undefined)return null;
  while(z%p!==r)z+=M;M*=p;
 }
 return z||M;
}
const up=new Set,lo=new Map;
for(const [m,A,B,V] of R['false:8']){
 if(A[12]!==6||B[12]!==6||V[6]!==null)throw Error('tail location');
 const [a0,b0]=pairs(A,B,0,V),[a1,b1]=pairs(A,B,1,V);
 const cuts=w=>sensors.map(c=>w.slice(4,8).reduce((sum,x,i)=>sum+(c>>i&1?x:0),0));
 const d0=cuts(a0).map((x,i)=>x-cuts(b0)[i]),d1=cuts(a1).map((x,i)=>x-cuts(b1)[i]-d0[i]);
 const roots=V[5]===null?[...new Set(d0.map((x,i)=>d1[i]?-x/d1[i]:0).filter(x=>x>0&&Number.isInteger(x)))]:[];
 const T=V[5]===null?roots.concat(Math.max(1,...roots)+1):[V[5]];
 for(const t of T){const [a,b]=pairs(A,B,t,V),mask=signmask(a,b);if(!mask)continue;
  if(V[5]===null&&!roots.includes(t)||find(a,b,false)!==null)up.add(mask);
 }

}

const guards=[21845,30840,32640];
if(R["false:6"].length||R["false:8"].length!==12||up.size!==8||[...up].some(m=>!guards.some(g=>(m&g)===g)))throw Error("upper completeness");
const exs=[[32640,[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40]],[30840,[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4]],[21845,[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1]]];
const deck=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()]);
for(const [m,a,b] of exs){
 if(signmask(a,b)!==m||fs(a)===fs(b)||deck(a)!==deck(b)||!cv(a.slice(0,-1),b.slice(0,-1),a.at(-1),true))throw Error("bad witness");
}
const order=[13,15,5,9,12,7,11,14,1,4,8,3,6,10,2];
const count=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const report=[];
for(let k=0,B=0;k<=15;k++){
 if(k)B|=1<<(order[k-1]-1);
 const mass=3*Math.min(k,2)+2*Math.max(0,Math.min(k-2,6))+Math.max(0,Math.min(k-8,6));
 const d=Math.min(...guards.map(g=>count(g&B)));if(d!==Math.floor(mass/3))throw Error("not balanced");
 report.push(d);
}
console.log({masks:[...up].sort((a,b)=>a-b),distanceByBudget:report});


const intervals=[1,3,7,15,2,6,14,4,12,8], dmax=Array(11).fill(0);
for(let m=0;m<1<<10;m++){
 let B=0;for(let i=0;i<10;i++)if(m>>i&1)B|=1<<(intervals[i]-1);
 const k=count(m),d=Math.min(...guards.map(g=>count(g&B)));
 dmax[k]=Math.max(dmax[k],d);
}
if(String(dmax)!=="0,1,1,2,2,3,3,4,4,4,4")throw Error("interval frontier");
console.log({intervalDistanceByBudget:dmax});
```
