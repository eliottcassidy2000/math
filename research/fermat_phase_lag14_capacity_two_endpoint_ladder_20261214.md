# An exact physical endpoint and the next lag-14 packing bounds

This is for **distinct physical 274177 slots only**, either full local phase or its 16-label quotient. The bounds do not apply when 2521 supplies additional information. Let d be the required minimum distance between distinct quotient classes (or between all distinct local phases for full recovery).

| Required distance d | Example use | Number of nonzero slots that can be omitted |
| --: | :-- | :-- |
| 136,722 | 68,360 wrong replies and one permanent erasure | **0** |
| 136,721 | 68,360 wrong replies | **2** |
| 136,720 | 68,359 wrong replies and one permanent erasure | **5–6** |
| 136,719 | 68,359 wrong replies | **8–10** |

Slot zero is constant and is excluded throughout. The starting nonzero bank has 274,176 slots. All displayed omission witnesses avoid the twelve retained XOR-bank slots in the [nested-cut staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md), so the bounds also apply when those twelve must be kept. Distances above 136,722 are impossible. The distance-136,721 result independently verifies the [physical endpoint packing](https://github.com/eliottcassidy2000/math/blob/a20788c67636f3376146c93d75baaf48b67005c5/research/fermat_phase_physical_cut_cap_and_maximal_error_packing_20261214.md); the new part is the capacity-two upper bound and the next two packing brackets.

## Pass from raw columns to a named omitted-edge ledger

The full-bank row distances come from the [dihedral slot table](https://github.com/eliottcassidy2000/math/blob/d7c713fcfe8bfd8f3b9ee7d95b350c17b11dfc62/research/fermat_phase_large_probe_dihedral_slot_orbits_erdos_20261214.md). The unique minimizing cyclic separation, up to sign, is 14, with distance 136,722. Every other nonzero separation has distance at least 136,758. All separation-14 pairs are cross-quotient.

Index the 64 critical pairs as (t,t+14) modulo 64. For each nonzero slot, mark the critical pairs it separates. Omitting that slot spends one unit at every marked pair. Each mark set has at least 18 pairs, so no slot can be omitted at distance 136,722. For distance 136,721 the mark sets of omitted slots must be disjoint. There can be at most three of them by 64/18. If there are three, at least one has weight 18 or 20. Up to rotation and reflection there are only five such choices to pin. Scanning compatible partners of each pinned choice excludes three. The disjoint pair 257 and 219975 attains two.

For distance 136,720 each critical pair has capacity two. Total capacity is 128, allowing at most seven omissions. Seven would have to consist entirely of weight-18 slots or of six weight-18 slots and one weight-20 slot. Here it matters that separation 14 gives **two separate cycles**, on the even and odd phase labels. Their capacities are 64 each.

* Every weight-18 slot spends (12,6) or (6,12) on the two cycles. Seven such slots have combined weight 126, with each parity load a multiple of six. Neither two loads at most 64 nor loads in the interval [62,64] can meet that requirement.
* With six weight-18 slots and one weight-20 slot, all 128 capacities must be saturated. The weight-20 slot must have split (10,10), and three of the six weight-18 slots must be even-heavy and three odd-heavy. There are only two dihedral types of (10,10) weight-20 slot. Pin one. In a perfect double cover the XOR of the seven named mark sets is zero. Hash the XORs of eligible even-heavy triples, then for each odd-heavy triple look up its XOR after adding the pinned slot's mask. Neither pinned type admits a match. Thus seven is impossible even before checking exact integer loads for the XOR candidates.

A capacity-two witness omits 119094, 62245, 219975, 84059, 121635. A capacity-three witness omits 94177, 25197, 170413, 39601, 222549, 69512, 37351, 49262. The min weight 18 gives the capacity-three upper bound floor(192/18)=10. In all witnesses, other lags have enough slack because at most eight slots are omitted. These statements use ordinary fixed-length minimum distance: to correct s wrong replies and e permanent erasures, the target is 2s+e+1.

The parity test is a small instance of why aggregate cut costs are insufficient: at seven omissions the total weight alone permits a solution, but the two cyclic capacities plus the **named** XOR of their used pairs exclude it.

## Exact replay

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

const p=274177,C0=sqpow(2,19,p);
const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
const G=Array.from({length:64},(_,t)=>sqpow(4,t,p));
const L=new Uint32Array(p),H=new Uint32Array(p);
for(let t=0;t<64;t++){let q=C0*G[t]%p,T=t<32?L:H;for(let k=0,z=2;k<p;k++,z=(z+q)%p)if(sq[(z*z%p-2+p)%p])T[k]|=1<<(t%32);}

const bit=(k,t)=>((t<32?L[k]:H[k])>>>(t%32))&1;
const d=Array.from({length:33},(_,i)=>{
 let n=0;for(let k=0;k<p;k++)n+=bit(k,0)^bit(k,i);return n;
});
if(d[14]!==136722||Math.min(...d.slice(1))!==d[14]||
   Math.min(...d.filter((_,i)=>i!==0&&i!==14))!==136758)throw Error("row distances");
const T=[[0]];
const W=[],by=new Map();
for(let k=1;k<p;k++){
 const a=(L[k]^((L[k]>>>14)|(H[k]<<18)))>>>0,b=(H[k]^((H[k]>>>14)|(L[k]<<18)))>>>0;
 const w=pop(a)+pop(b),x=pop(a&0x55555555)+pop(b&0x55555555);
 const t=[k,a,b,w,x];W.push(t);by.set(k,t);
}
if(Math.min(...W.slice(0,1).map(t=>t[3]))<18||W.some(t=>t[3]<18)||W.length!==274176)throw Error("minimum cut");
const inv=new Uint32Array(p);inv[1]=1;
for(let k=2;k<p;k++)inv[k]=(p-Math.floor(p/k)*inv[p%k]%p)%p;
const J=2*inv[C0]%p*inv[C0]%p;
function reps(test){
 const mark=new Uint8Array(p),R=[];
 for(const s of W)if(test(s)&&!mark[s[0]]){
  R.push(s);let k=s[0];do{mark[k]=mark[J*inv[k]%p]=1;k=4*k%p;}while(k!==s[0]);
 }
 return R;
}
const R1=reps(s=>s[3]<=20);
if(R1.map(t=>t[0]).join()!=="257,353,793,3871,4566")throw Error("shortest orbits");
const disjoint=(x,y)=>!(x[1]&y[1])&&!(x[2]&y[2]);
for(const q of R1){
 const X=W.filter(x=>x[3]<=64-18-q[3]&&disjoint(q,x));
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)if(disjoint(X[i],X[j]))throw Error("three omissions");
}
const omit1=[257,219975];
if(!disjoint(...omit1.map(k=>by.get(k))))throw Error("two omissions");

const high=W.filter(t=>t[3]===18&&t[4]===12),low=W.filter(t=>t[3]===18&&t[4]===6);
const mid=reps(t=>t[3]===20&&t[4]===10);
if(high.length!==64||low.length!==64||W.filter(t=>t[3]===18).length!==128||
   mid.map(t=>t[0]).join()!=="793,3871")throw Error("parity types");
function triple(A,fn){
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++){
  const x=A[i],y=A[j],z=A[k];
  if(x[1]&y[1]&z[1]||x[2]&y[2]&z[2])continue;
  fn(x[1]^y[1]^z[1],x[2]^y[2]^z[2]);
 }
}
const keys=new Set(); triple(high,(a,b)=>keys.add(a+":"+b));
for(const q of mid)triple(low,(a,b)=>{
 if(keys.has((a^q[1])+":"+(b^q[2])))throw Error("XOR match for seven omissions");
});
function verify(S,slack){
 const retained12=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
 if(S.some(k=>retained12.includes(k))||new Set(S).size!==S.length)throw Error("omit retained?");
 for(let t=0;t<64;t++)if(S.reduce((s,k)=>s+(bit(k,t)^bit(k,(t+14)&63)),0)>slack)throw Error("witness overload");
}
verify(omit1,1);
const omit3=[94177,25197,170413,39601,222549,69512,37351,49262];
verify(omit3,3);

verify([119094,62245,219975,84059,121635],2);

```
