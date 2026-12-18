# The entire seven-chunk cap-42 inventory is rejected at prime 107

[Parmenides's seven-chunk selector](https://github.com/eliottcassidy2000/abstract-structures/blob/fcbe271edba6a742f0b8b2d8eb37b160fbc79ada/abstract-concepts/gilbreath-cap42-seven-chunk-square-cube-selector.md) fixes suffix (15,0) and the joint base-4/base-8 inventory of upper chunks (18,33,47,49,56). It reaches all 195 CRT addresses in one coset. I tested the **whole inventory**, not just the 195 selected representatives: enumerate every admissible multiset and every distinct ordering of the five chunks with top chunk at least 16. This preserves actual lengths and the 32 marked histograms. Exactly 35,784 words result.

| Sieve through | 7 | 11 | 13 | 17 | 23 | 31 | 37 | 41 | 103 | 107 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| All sixteen sites survive | 6,952 | 1,289 | 320 | 97 | 16 | 4 | 3 | 1 | 1 | 0 |

The last start is 2,544,948,998,159 (residue 3389 modulo 4095). The sites at offsets 80 and 294 are both divisible by 107, so 107 is the exact cutoff for this family under a simultaneous initial-prime sieve. This obstruction concerns only the given inventory, suffix, and actual digit lengths. It does not eliminate all seven-chunk inventories, nor the spacing-150 shapes without those marks.

The separate [eleven-chunk construction](https://github.com/eliottcassidy2000/math/blob/77e52aacfbbe7587c617f71f865adbc8043e0ead/research/weil-gilbreath-eleven-chunk-joint-histogram-wheel.md) uses one live carry chunk and only one fixed suffix chunk; its 33 wheel-passing canonical raw boards are all rejected by 11 or 17. The two constructions are different fibers and neither implies primality from coverage.

## Replay

```js
const A=[0,1,21,27,34,40,60,72],B=[0,1,22,25,36,39,60,72];
const shifts=A.map(x=>2*x).concat(B.map(x=>150+2*x)),V=[18,33,47,49,56],suffix=15;
const marks=Array.from({length:64},(_,x)=>[x&3,x>>2&3,x>>4&3,4+(x&7),4+(x>>3)]);
const w=marks.map(M=>M.reduce((s,i)=>s+16**i,0)); // No count reaches 16.
const target=V.reduce((s,x)=>s+w[x],0),bank=new Map();
const all=new Set();function save(P){function perm(v,L){
if(!L.length){if(v[4]<16)return;const N=[suffix,0,...v].reduceRight((n,x)=>64n*n+BigInt(x),0n); all.add(N);bank.set(Number(N%4095n),N);return}
for(let i=0;i<L.length;i++)if(!i||L[i]!==L[i-1])perm([...v,L[i]],L.filter((_,j)=>i!==j));
}perm([],P);}
const caps=Array(12).fill(0),counts=Array(12).fill(0);
for(const x of V)for(const m of marks[x])caps[m]++;
function gen(P,lo,h){if(P.length===5){if(h===target)save(P);return;}
 for(let a=lo;a<64;a++){for(const i of marks[a])counts[i]++;
 if(marks[a].every(i=>counts[i]<=caps[i]))gen([...P,a],a,h+w[a]);
 for(const i of marks[a])counts[i]--;}}
gen([],0,0);
function hist(x,b){const C=Array(Number(b)).fill(0);while(x){C[Number(x%b)]++;x/=b;}return C.join();}
const legal=Array.from({length:4095},(_,x)=>x).filter(x=>[3,5,7,13].every(p=>shifts.every(h=>(x+h)%p)));
if(bank.size!==195||[...bank.keys()].some(x=>x%21!==8)||legal.length!==9||legal.some(x=>!bank.has(x))||
 [...bank.values()].some(n=>!(n%2n)||n<64n**6n||n>=64n**7n))throw Error("coverage");
for(const h of shifts)for(const b of [4n,8n])if(new Set([...bank.values()].map(n=>hist(n+BigInt(h),b))).size!==1)throw Error("hist");
let remain=[...all];const count=[];
for(let p=2;p<=503;p++)if(p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0)){remain=remain.filter(n=>shifts.every(h=>(n+BigInt(h))%BigInt(p)!==0n));count.push([p,remain.length]);if(p===103&&(remain.length!==1||remain[0]!==2544948998159n))throw Error('last');if(!remain.length)break};
if(all.size!==35784||remain.length||count.at(-1).join()!=='107,0'||count.at(-2).join()!=='103,1')throw Error('sieve');
```
