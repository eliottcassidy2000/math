# Five added slots are necessary and sufficient for mixed Fermat phase faults

**Exact result for extending the original inventory.** Keep all 31 existing slots of the [Fermat phase bank](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4). To tolerate one wrong answer plus one flagged permanent erasure, without repeated reads, the minimum extension is **five raw slots**: at least three at prime 2521 and at least two at prime 274177. One optimal extension is:

| Prime | Added zero-based raw slots |
| -- | -- |
| 2521 | 9, 90, 1095 |
| 274177 | 63448, 214383 |

The resulting 36-slot bank also tolerates any three permanent erasures. The proof does not minimize the number of adaptive attempts, or the size of a bank designed from scratch. It recovers the phase, not primality.

## Keep the actual difference pairs by register

A fixed bank handles one erasure plus one wrong answer exactly when its code has minimum Hamming distance ≥4: after erasing a slot, the two possible one-error balls must be disjoint. If a pair is at distance ≤3, erase one disputed coordinate (when present) and choose all other shared replies by splitting the at most two remaining differences. A deterministic adaptive strategy that never rereads then has the same transcript for the two phases, whether or not it chooses to ask those particular slots. Similarly, distance ≥4 is necessary and sufficient for three permanent erasures. This is the unit-distance version of the [named endpoint-mask test](https://github.com/eliottcassidy2000/abstract-structures/blob/d3dfbc4e3c0d11753341be58c3948fcad36426cb/abstract-concepts/tournament-shuffle-endpoint-fault-vertex-cover.md); our faults are replies, not physical endpoints.

The phase pairs are (i,j), with i among 1260 small-prime labels, j among 64 large-prime labels, and i≡j mod 4. A raw slot at one prime reads only its own label. Consequently the global distance is the sum of the two local distances. The [three-erasure witnesses](https://github.com/eliottcassidy2000/math/blob/a857c28ebc78aa846487e3bcb00ab4661d52c948/research/fermat_phase_two_permanent_erasures_exact_seventeen_erdos_20261214.md) are the first examples of an entire class of differences with this property:

* There are **122** same-class small-prime pairs at local distance three. Match each with any of the 16 large-prime labels in its class. No large-prime slot can separate one of these whole-phase pairs. Across all 2,500 raw alternatives outside the 21-slot small bank, the best single new slot covers 81 of the 122 named pairs. **No pair** of new small-prime slots covers all 122 (exact two-mask OR check).
* There are **64** same-class large-prime pairs at local distance three. Each matches any of the 315 small-prime labels in its class. Among the 274,167 raw alternatives to the ten existing large-prime slots, the largest cover has size **49**, so two new large-prime slots are necessary.
* There are another **105 whole-phase pairs** at distance three across different classes. Either prime may repair one of these. They are not interchangeable with the same-class pairs. Altogether the original bank has 122·16+64·315+105=22,217 unordered pairs at distance three and no pair closer.

In the enlarged bank, counting all pairs by their two local distances and the shared class gives **zero** pairs at distances one, two or three and **24,901** at distance four. Every slot of the displayed enlarged bank belongs to the difference set of at least one of those distance-four pairs. Hence this particular bank is also **deletion-minimal**: removing any original or added slot from it loses the mixed-fault guarantee. This last claim is about the displayed bank only.

## Exact replay

The local distance tables track, for each unordered pair of residue classes and each local distance, the pair count and the bitwise union of differing slots. For distinct classes the labels can be oriented by increasing class; for equal classes at every summed distance ≤4, only one factor can differ, so no orientation multiplier is needed. (Within each class both original local distances are at least three.) The raw mask scan enumerates all available new coordinates at each prime, not a restricted menu. The choice of separate carrier blocks and retained class labels comes from the [factorized lie ledger](https://github.com/eliottcassidy2000/math/blob/294f8a399d9fd25a4ad7f4dff8a51a1cf/research/fermat_phase_factorized_lie_ledger_and_pair_pruning.md); additive distances alone would not identify which named pairs a new slot repairs.

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");



function same(W){
 const r=[];
 for(let i=0;i<W.length;i++)for(let j=i+4;j<W.length;j+=4)if(pop(W[i]^W[j])===3)r.push([i,j]);
 return r;
}
function rawMasks(p,o,n,Q,edges){
 const sq=new Uint8Array(p);
 for(let i=0;i<p;i++)sq[i*i%p]=1;
 const tmp=new Uint8Array(n),cols=Array.from({length:Math.ceil(edges.length/32)},()=>new Uint32Array(p));
 const X=[],D=[],F=[];
 for(let i=0;i<n;i++){const [a,b]=board(p,o,i+8);X.push(a+1);D.push(b);F.push((a*a+1)%p);}
 const allowed=new Uint8Array(p).fill(1); for(const k of Q)allowed[k]=0;
 for(let k=0;k<p;k++){
  for(let i=0;i<n;i++)tmp[i]=sq[(X[i]*X[i]%p-F[i]+p)%p];
  if(allowed[k])for(let j=0;j<edges.length;j++){
    const [a,b]=edges[j]; if(tmp[a]!==tmp[b])cols[j>>5][k]|=1<<(j%32);
  }
  for(let i=0;i<n;i++){X[i]+=D[i];if(X[i]>=p)X[i]-=p;}
 }
 return cols;
}
function target(N){return Array.from({length:Math.ceil(N/32)},(_,i)=>-1>>>Math.max(0,32*(i+1)-N));}
const S1=same(w1),S2=same(w2);
const c1=rawMasks(2521,1260,1260,A,S1),c2=rawMasks(274177,128,64,B,S2);
const t1=target(S1.length);
let max1=0,max2=0,pairs1=0;
for(let i=0;i<2521;i++)if(!A.includes(i)){
 max1=Math.max(max1,c1.reduce((s,z)=>s+pop(z[i]),0));
 for(let j=i+1;j<2521;j++)if(!A.includes(j)&&c1.every((z,k)=>((z[i]|z[j])>>>0)===t1[k]))pairs1++;
}
for(let i=0;i<274177;i++)if(!B.includes(i))max2=Math.max(max2,c2.reduce((s,z)=>s+pop(z[i]),0));
if(S1.length!==122||S2.length!==64||max1!==81||pairs1!==0||max2!==49)throw Error("addition lower bound");

const AA=A.concat([1095,9,90]),BB=B.concat([63448,214383]);
const X=words(2521,1260,1260,AA),Y=words(274177,128,64,BB);
function collect(V,cut){
 const tab=Array.from({length:4},()=>Array.from({length:4},()=>Array.from({length:cut+1},()=>[0,0])));
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
  const diff=V[i]^V[j],d=pop(diff),a=Math.min(i%4,j%4),b=Math.max(i%4,j%4);
  if(d<=cut){tab[a][b][d][0]++;tab[a][b][d][1]|=diff;}
 }
 return tab;
}
function allPairs(A,B,cut){
 const x=collect(A,cut),y=collect(B,cut),counts=Array(cut+1).fill(0),L=Array(cut+1).fill(0),R=Array(cut+1).fill(0);
 let cross=0;
 for(let a=0;a<4;a++)for(let b=a;b<4;b++)
 for(let d=0;d<=cut;d++)for(let e=0;e+d<=cut;e++){
   const [nc,mc]=x[a][b][d],[nd,md]=y[a][b][e];
   if(!d&&!e&&a===b)continue;
   const n=(nc+(a===b&&d===0?315:0))*(nd+(a===b&&e===0?16:0));
   if(!n)continue;
   counts[d+e]+=n;L[d+e]|=mc;R[d+e]|=md;if(a!==b)cross+=n;
 }
 return {counts,L,R,cross};
}
const old=allPairs(w1,w2,3), fresh=allPairs(X,Y,4);
if(old.counts.join()!=="0,0,0,22217"||old.cross!==105)throw Error(JSON.stringify(old));
if(fresh.counts.join()!=="0,0,0,0,24901"||fresh.L[4]!==0xFFFFFF||fresh.R[4]!==0xFFF)throw Error(JSON.stringify(fresh));
console.log({max1,max2,pairs1,old,fresh});

```
