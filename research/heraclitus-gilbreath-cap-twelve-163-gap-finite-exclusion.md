# Cap-twelve windows through 10^36 have at most 162 prime gaps

2026-12-19. This tightens the [previous bounded exclusion](https://github.com/eliottcassidy2000/math/blob/d6f5a65cfa11cc4fcabc0dac3be31a3db5423aa8/research/heraclitus-gilbreath-cap-twelve-164-gap-finite-exclusion.md) by one at a different height bound. There is no new lower bound and no implication for all prime starts or for the binary reset depth.

Extend [Gauss's normalized wheel](https://github.com/eliottcassidy2000/math/blob/ec977d6167f6b2eb034eeda5725d57628e0c2471/research/gauss-gilbreath-cap-twelve-raw-window-61-wheel-bound.md) to 163, keeping maximal runs of at least 164 points. This leaves 2,678 normalized runs: 2,646 of length 164 and 32 of length 165. For a consecutive-prime window of 164 points starting above 163, inserting all wheel survivors between the marked endpoints keeps all gaps at most 12. Consequently the marked shape is either one of the 164-point runs or a single omission from a 165-point run. An interior deletion is allowed only if its two adjacent gaps sum to at most 12. The 64 endpoint omissions and 2,636 allowed interior omissions, counted with multiplicity, all normalize to shapes already in the 164-point bank. Thus there are exactly 2,646 distinct candidate offset shapes. This is the completeness step: keeping only consecutive wheel blocks without checking interior omissions would not suffice.

For each normalized shape try the start phases not making any mark divisible by each sieving prime. Combine phases by CRT and keep residues with a possible start in the bound. Once the period exceeds the bound, each residue represents at most one integer and the remaining primes are direct filters. The exact counts of (shape, bounded residue or start) pairs are:

| Last sieving prime | Pairs |
|---:|---:|
| 97 | 15,165,047 |
| 101 | 1,393,409 |
| 103 | 157,677 |
| 107 | 19,038 |
| 109 | 2,072 |
| 113 | 164 |
| 127 | 6 |
| 131 | 1 |
| 137 | 0 |

At 131 the last start is `206264135975938360138906236007768447`; offset 1032 gives a multiple of 137. The largest run starting at a prime at most 163 has 31 gaps, checked separately by trial division. No claim is made that any start has exactly 162 gaps. This is a cap-twelve specialization inspired by finite prime-gap/Gilbreath experiments, not a result about general prime gaps or Rule 30.

Exact replay (Gauss's wheel construction with the lower discard cutoff and additional residue screens, then bounded CRT):

```js
const K=164,M=9699690,W=23*M, u=new Uint8Array(M),L=[];
for(const p of [2,3,5,7,11,13,17,19])for(let x=0;x<M;x+=p)u[x]=1;
for(let x=1;x<M;x+=2)if(!u[x])L.push(x);
function put(A,w){if(w.length>=K){const z=w.map(x=>x-w[0]);A.set(z.join(","),z);}}
let A=new Map(),a=[],first=null,last=-W;
for(let j=0;j<23;j++)for(const y of L){
 const x=j*M+y;if(x%23===0)continue;
 if(x-last>12){if(a.length){if(!first)first=a;else put(A,a);}a=[];}
 a.push(x);last=x;
}
if(first[0]+W-last<=12)put(A,a.concat(first.map(x=>x+W)));
else {put(A,a);put(A,first);}
let stats=[];function log(p){let best=0;for(const a of A.values())best=Math.max(best,a.length);stats.push([p,A.size,best]);}
log(23);
for(const p of [29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163]){
 let B=new Map();
 for(const w of A.values())for(let r=0;r<p;r++){
  let g=[],l=-13;
  for(const x of w)if((x+r)%p!==0){if(x-l>12){put(B,g);g=[];}g.push(x);l=x;}
  put(B,g);
 }
 A=B;log(p);
}

const T=new Map(), ext=new Set(), counts=[0,0,0];
for(const s of A.values())if(s.length===164) ext.add(s.join(","));
for(const s of A.values()){
 for(const i of (s.length===164?[-1]:s.map((_,i)=>i))){
  if(i>0&&i<s.length-1&&s[i+1]-s[i-1]>12)continue;
  const v=s.filter((_,j)=>i!==j), w=v.map(x=>x-v[0]), key=w.join(",");
  T.set(key,w);
  if(i!==-1){counts[(i===0||i===s.length-1)?0:1]++;if(!ext.has(key))counts[2]++;}
 }
}
if(T.size!==2646||ext.size!==2646||String(counts)!=="64,2636,0")throw Error("shape census");
const ps=[];
for(let p=2;p<=137;p++)if(!ps.some(q=>p%q===0))ps.push(p);
const blocks=[...T.values()].map(w=>({w,rows:ps.map(p=>{
 const a=new Uint8Array(p);for(const x of w)a[(p-x%p)%p]=1;
 return [...a.keys()].filter(i=>!a[i]);
})}));
const check=()=>{
const B=10n**36n;
const pref=[1n],mult=[];
for(let j=0;j<ps.length;j++){
 const p=ps[j],bp=BigInt(p), M=pref[j],mp=Number(M%bp);let inv=1;
 while(inv*mp%p!==1)inv++;
 pref.push(M*bp);mult.push(Array.from({length:p},(_,i)=>M*BigInt((i*inv)%p)));
}
const live=new Array(ps.length).fill(0), lshape=new Array(ps.length).fill(0), witness=[];

for(let {w,rows} of blocks){
 let a=[0n];
 for(let j=0;j<ps.length&&a.length;j++){
  let b=[],p=ps[j],bp=BigInt(p);
  if(pref[j]>B){
   const good=new Uint8Array(p);for(const y of rows[j])good[y]=1;
   for(const x of a)if(good[Number(x%bp)])b.push(x);
  }else{
   for(const x of a){
    const d=Number(x%bp);
    for(const y of rows[j]){
     const z=x+mult[j][(p+y-d)%p];
     if(z>163n&&z<=B || pref[j+1]<=B&&z<=B)b.push(z);
    }
   }
  }
  live[j]+=b.length;if(b.length)lshape[j]++;
  if(j>=25&&b.length&&b.length<10)for(const x of b)witness.push([p,String(x),w.join(",")]);
  a=b;
  if(j===ps.length-1&&a.length)throw Error(JSON.stringify(witness.slice(-4)));
 }
}
return {live,lshape,witness};
};
const {live,witness}=check();
if(String(live.slice(24))!=="15165047,1393409,157677,19038,2072,164,6,1,0")throw Error("CRT census");
const fin=witness.filter(([p])=>p===131);
if(fin.length!==1||fin[0][1]!=="206264135975938360138906236007768447"||
 String(fin[0][2].split(",").map(Number).filter(x=>(BigInt(fin[0][1])+BigInt(x))%137n===0n))!=="1032")
 throw Error("last pair");
const P=[];
for(let n=2;n<=3000;n++)if(!P.some(p=>n%p===0))P.push(n);
let small=0;
for(let i=0;P[i]<=163;i++){let j=i;while(P[j+1]-P[j]<=12)j++;
 if(j+1===P.length)throw Error("short tail");small=Math.max(small,j-i);}
if(small!==31)throw Error("small starts");

```
