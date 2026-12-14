# Preserve the Fermat quotient parity: exact two-error repair and one-error census

Keep the ten original raw large-prime slots and the [forced XOR pair 133547, 135026](https://github.com/eliottcassidy2000/abstract-structures/blob/3ad247e201d3fb95b5e9ccfb8a68be5e6c08d65a/abstract-concepts/fermat-phase-quotient/two-appended-xor-slots.md). The bit specified by that parity is the length-16 binary encoding of 4561 in quotient order. Allow distinct extra raw slots, each queried once, and no small-prime information.

* **One wrong reply:** the minimum is two extra slots as in [Euler's repair](https://github.com/eliottcassidy2000/abstract-structures/blob/0cf0b5c2564e8679ae577cc1c8d16775e0a3ed1a/abstract-concepts/fermat-phase-quotient/retaining-the-xor-pair-error-repair.md). There are exactly **53,546,862** unordered minimum repairs. The lexicographically first sorted pair is **1, 1611**.
* **Two wrong replies:** the minimum is **four** extra slots, attained by **74434, 76035, 24777, 257612**. The minimum across different bit values in the resulting sixteen-slot bank is exactly five. The six-slot noiseless XOR formula is unchanged.
* **Every minimal one-error extension still has only the original nonzero quotient parity in its linear span.** Thus the error tolerance does not arise from acquiring an alternate quotient XOR.

These are conditional on keeping the two parity slots and preserving the same bit. They neither solve primality nor provide those error budgets for the full quotient or the full CRT phase.

## Short-distance census

Distinguishing opposite bits with e bad replies requires cross-bit distance at least 2e+1. The 12-slot bank has one opposite-bit pair at distance one (phases 16 and 34) and 18 at distance two. Hence for one error both new slots must split the first pair. There are 137,305 candidates. Assign each its 18-bit failure mask on the other pairs; there are 106,700 occupied masks. If f(m) is the number of candidates with mask m and Z is the subset-zeta sum of f, the number of unordered repairs is
```
(sum_m f(m) Z(complement(m)) − f(0)) / 2.
```
The summand counts ordered disjoint masks. The correction removes exactly the self-pairs, which can occur only for an empty failure mask. There are none here. Select the least slot whose complementary-mask sum permits a partner, then the least partner, to get the lexicographic witness.

For two errors, the same distance-one pair requires four additional separations, so three new slots cannot suffice. The displayed four-slot witness passes the complete distance-five check on the 960 opposite-bit pairs. It can be verified independently of the heuristic used to locate it.

## No new parity at one-error optimum

Reduce the 48 marked K4 relative bits modulo the span of the original twelve signatures (rank eleven). The only new physical slot mapping to zero is slot 0, which is constant and cannot split the distance-one pair. The reduced signatures of all new slots are distinct. Thus any two distinct nonconstant added slots are independent modulo that span. The space of quotient-only parities stays one-dimensional. A robust report is instead obtained by taking the bit shared by all phases within the allowed error radius of the received word.

## Two-error bounds without preserving a designated bit

The [general append-only lower bound](https://github.com/eliottcassidy2000/math/blob/3eb82434bab859434a69207e52a56fd1bc1d8f7e/research/fermat_phase_append_only_quotient_and_local_one_error_20261214.md) is five new slots for the whole quotient with two wrong replies. A seven-slot extension is **135642, 273654, 5070, 53089, 37904, 63790, 38**, giving exact cross-quotient distance five. For all 64 large-prime phases, a seven-slot extension is **172234, 115336, 140627, 74988, 85220, 34125, 2278**, giving overall distance five. Thus the resulting local brackets with no small-prime reads are **5–7** for the whole quotient and **5–7** for all 64 phases, not exact minima.

## Replay

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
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




{
const E=[[],[[11,50],[14,21],[16,34],[22,59],[23,48],[26,35],[29,34],[30,49],[38,51],[42,53]],[[0,7],[0,35],[0,49],[1,12],[1,35],[2,5],[3,40],[3,45],[3,50],[3,58],[4,17],[4,61],[5,35],[5,63],[6,15],[6,16],[6,53],[7,20],[8,33],[9,18],[9,60],[10,20],[10,31],[10,49],[11,34],[12,47],[13,16],[13,39],[13,47],[14,23],[14,56],[14,59],[16,29],[16,39],[17,27],[17,32],[17,48],[18,37],[18,60],[19,21],[19,30],[19,54],[19,57],[19,62],[20,49],[20,59],[21,27],[21,30],[22,44],[22,61],[23,45],[23,56],[24,43],[25,32],[27,48],[28,51],[28,62],[30,51],[33,36],[33,42],[34,57],[35,40],[36,42],[40,45],[40,58],[40,63],[41,52],[42,44],[43,60],[44,55],[44,61],[46,61],[51,62],[54,57]]], p=274177;
const sq=new Uint8Array(p),cs=[];for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const wb=k=>cs.map(C=>{let x=(2+C*k)%p;return sq[(x*x-2+p)%p];});
const banned=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949]);
function components(x,y=null){
 const d=Array.from({length:16},(_,i)=>i),root=i=>d[i]===i?i:(d[i]=root(d[i]));
 for(const [i,j] of E[1])if(!y||x[i]===x[j]||y[i]===y[j])d[root(i>>2)]=root(j>>2);
 for(const [i,j] of E[2])if(x[i]===x[j]&&(!y||y[i]===y[j]))d[root(i>>2)]=root(j>>2);
 const sets=new Map;for(let i=0;i<16;i++){const x=root(i);if(!sets.has(x))sets.set(x,[]);sets.get(x).push(i);}
 return [...sets.values()];
}

const Z=[[0,30,4],[0,31,4],[0,35,2],[0,46,4],[1,12,4],[1,35,3],[2,37,3],[2,38,4],[3,28,4],[3,30,4],[3,33,4],[3,45,3],[3,47,4],[4,12,3],[4,14,3],[4,30,4],[4,32,4],[4,33,4],[4,44,4],[4,46,4],[4,61,4],[5,28,4],[5,29,4],[5,31,4],[5,35,2],[5,36,3],[5,62,4],[5,63,2],[6,12,4],[6,13,4],[6,15,2],[6,34,4],[6,44,3],[6,46,3],[7,12,4],[7,14,4],[7,15,4],[7,32,3],[7,46,3],[8,33,3],[9,13,4],[9,14,4],[9,37,4],[9,38,3],[9,60,3],[10,30,4],[10,31,2],[10,46,4],[11,13,3],[11,28,4],[11,29,4],[11,33,4],[11,34,3],[11,46,4],[12,55,3],[12,58,4],[12,59,4],[13,16,3],[13,22,4],[13,48,3],[13,59,4],[14,17,4],[14,19,3],[14,21,2],[14,22,4],[14,23,3],[14,27,4],[14,48,3],[14,56,2],[14,57,3],[14,59,2],[15,22,4],[15,24,4],[15,25,4],[15,43,4],[15,55,3],[15,59,4],[16,29,2],[16,31,4],[16,34,1],[16,39,3],[17,32,3],[17,45,4],[18,37,2],[18,38,3],[18,60,3],[19,28,4],[19,30,2],[19,44,4],[19,45,3],[19,62,4],[20,61,3],[21,30,3],[21,37,4],[21,45,4],[22,37,4],[22,38,3],[22,39,4],[22,44,3],[22,61,3],[23,45,3],[23,47,4],[24,37,4],[25,29,3],[25,32,3],[25,34,4],[26,35,2],[26,62,4],[27,39,4],[27,45,4],[28,40,4],[28,42,4],[28,51,4],[28,52,4],[28,55,4],[28,58,3],[29,43,3],[29,57,4],[30,49,2],[30,51,4],[30,55,4],[30,57,4],[30,58,3],[30,59,3],[31,48,4],[32,48,4],[32,55,4],[32,56,3],[33,40,4],[33,42,2],[33,48,4],[33,52,4],[34,43,4],[34,50,4],[34,56,4],[34,57,3],[35,40,4],[35,52,4],[36,41,3],[36,42,3],[36,52,3],[36,53,4],[37,56,4],[38,49,4],[38,51,2],[39,50,4],[39,53,4],[39,54,4],[40,45,3],[40,47,4],[40,60,4],[40,63,4],[41,44,4],[41,62,4],[41,63,4],[42,44,2],[42,45,3],[42,46,4],[43,60,3],[44,52,4],[44,55,2],[44,59,3],[45,48,3],[45,56,4],[45,58,4],[46,49,4],[46,52,4],[46,55,4],[47,48,4],[51,60,4],[51,61,4],[51,62,2],[51,63,4],[52,60,4],[52,61,4],[52,63,4]];const L=Z.filter(x=>x[2]===2),f=new Uint32Array(1<<L.length),ids=new Int32Array(f.length);ids.fill(-1);
let elig=0;
for(let k=0;k<p;k++)if(k!==133547&&k!==135026&&!banned.has(k)){
 const b=wb(k);if(b[16]===b[34])continue;
 let m=0;L.forEach(([i,j],s)=>{if(b[i]===b[j])m|=1<<s;});f[m]++;elig++;if(ids[m]===-1)ids[m]=k;
}
const t=f.slice(),M=t.length-1;for(let b=1;b<=M;b*=2)for(let i=0;i<=M;i++)if(i&b)t[i]+=t[i^b];
let sum=0,types=0,x=-1;for(let i=0;i<=M;i++)if(f[i]){sum+=f[i]*t[M^i];types++;if(t[M^i]-(i===0?1:0)>0&&(x===-1||ids[i]<x))x=ids[i];}
let y=-1, wx=wb(x);for(let k=x+1;k<p;k++)if(k!==133547&&k!==135026&&!banned.has(k)){
 const b=wb(k);if(b[16]===b[34]||L.some(([i,j])=>b[i]===b[j]&&wx[i]===wx[j]))continue;y=k;break;
}
if(elig!==137305||types!==106700||(sum-f[0])/2!==53546862||f[0]!==0||x!==1||y!==1611)throw Error('repair census');}
{
const E=[[],[[11,50],[14,21],[16,34],[22,59],[23,48],[26,35],[29,34],[30,49],[38,51],[42,53]],[[0,7],[0,35],[0,49],[1,12],[1,35],[2,5],[3,40],[3,45],[3,50],[3,58],[4,17],[4,61],[5,35],[5,63],[6,15],[6,16],[6,53],[7,20],[8,33],[9,18],[9,60],[10,20],[10,31],[10,49],[11,34],[12,47],[13,16],[13,39],[13,47],[14,23],[14,56],[14,59],[16,29],[16,39],[17,27],[17,32],[17,48],[18,37],[18,60],[19,21],[19,30],[19,54],[19,57],[19,62],[20,49],[20,59],[21,27],[21,30],[22,44],[22,61],[23,45],[23,56],[24,43],[25,32],[27,48],[28,51],[28,62],[30,51],[33,36],[33,42],[34,57],[35,40],[36,42],[40,45],[40,58],[40,63],[41,52],[42,44],[43,60],[44,55],[44,61],[46,61],[51,62],[54,57]]], p=274177;
const sq=new Uint8Array(p),cs=[];for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const wb=k=>cs.map(C=>{let x=(2+C*k)%p;return sq[(x*x-2+p)%p];});
const banned=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949]);
function components(x,y=null){
 const d=Array.from({length:16},(_,i)=>i),root=i=>d[i]===i?i:(d[i]=root(d[i]));
 for(const [i,j] of E[1])if(!y||x[i]===x[j]||y[i]===y[j])d[root(i>>2)]=root(j>>2);
 for(const [i,j] of E[2])if(x[i]===x[j]&&(!y||y[i]===y[j]))d[root(i>>2)]=root(j>>2);
 const sets=new Map;for(let i=0;i<16;i++){const x=root(i);if(!sets.has(x))sets.set(x,[]);sets.get(x).push(i);}
 return [...sets.values()];
}

const seeds=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
function sig(w){let z=0;for(let i=0;i<64;i+=4)for(let j=1;j<4;j++)z=2*z+(w[i]^w[i+j]);return BigInt(z);}
const piv=[],mask=[];let rank=0;
for(let k of seeds){let z=sig(wb(k));for(let j=47;j>=0;j--)if(z&(1n<<BigInt(j))){if(piv[j])z^=piv[j];else{piv[j]=z;mask.push([1n<<BigInt(j),z]);rank++;break;}}}
mask.sort((a,b)=>a[0]>b[0]?-1:1);
const tbl=new Map,rep=[],zero=[];
for(let k=0;k<p;k++)if(!seeds.includes(k)){
 let z=sig(wb(k));for(const [a,b] of mask)if(z&a)z^=b;
 if(!z)zero.push(k);
 if(tbl.has(z))rep.push([tbl.get(z),k]);else tbl.set(z,k);
}
if(rank!==11||String(zero)!=='0'||rep.length)throw Error('quotient rank');}
{
const tests=[
 [[133547,135026,74434,76035,24777,257612],0],
 [[135642,273654,5070,53089,37904,63790,38],1],
 [[172234,115336,140627,74988,85220,34125,2278],2]
];
for(const [slots,type] of tests){
 const Z=words(274177,128,64,slots).map((x,i)=>x<<10|w2[i]);let min=99;
 for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
  const b=((4561>>>(15-(i>>2)))^(4561>>>(15-(j>>2))))&1;
  if(type===0?b:type===1?(i>>2)!==(j>>2):true)min=Math.min(min,pop(Z[i]^Z[j]));
 }
 if(min!==5)throw Error('distance-five witness');
}
}
```
