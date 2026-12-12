# The named 817-site wheel has sixteen exact 814-site descendants

The [817-site 199# component](https://github.com/eliottcassidy2000/math/commit/901313bde2c87addccfc1a5b1be2b78f90f206bf) has no admissible 815-site subset, even with gaps ignored. Its exact eventual cap-18 maximum is **814 sites**, attained by **16 patterns**, all first realizable as full wheel components at cutoff **229**. This is the *new* component from the global 199# sharpness example, not the earlier named 819-site parent with maximum 811.

If we instead start at this component's own 191# ancestor, with 819 sites, and allow the 193–199 phases to change, the same maximum **814** holds. There are now **54** optimal physical patterns: six first occur at **223**, the other 48 at **229**. This is a local inheritance calculation, not an improved global prime bound or a claim that any of the patterns occur among actual primes.

## Complete removal lists

Use offsets from the published base in [0,6908]. Set
```
B = {3698,6536}
D = {1566,3906,4008,4016,4712,5192,5702,5858}.
```
From the 199# component delete precisely 1490, one member of B, and one member of D. All 16 attain the cap, keep both endpoints, and first occur at 229.

The 191# ancestor consists of those 817 marks plus offsets 1808 and 2372. From it there are two kinds of optimum:
```
{1490,1808,c,b,d},  c ∈ {2372,5052,5412}, b ∈ B, d ∈ D  (48 at cutoff 229);
{1490,1518,c,b,3906}, c ∈ {2372,5052,5412}, b ∈ B       (6 at cutoff 223).
```
All patterns keep the same span 6908. In particular, changing the early wheel cuts helps the cutoff, not the final length. Ignoring the gap cap expands the 814 families to 90 and 406, respectively, but still cannot gain one more site.

## Exact branching and cutoff checks

A candidate subset must miss a residue class at every prime. Whenever the current set fills all classes modulo p, branch on the complete class to delete. At a prime already missing a class, skipping deletion is exhaustive for finding a *maximum*: it preserves a superset of every possible continuation. In the physical version, split the remainder at every gap exceeding 18. Later deletions cannot reunite components. If the target optimum is attained, a terminal set or component at that target cannot conceal additional target subsets: a larger terminal would contradict the upper exclusion. This justifies enumerating the whole family, not only testing existence.

For a final subset, test each deleted parent site against every p: a residue can cover it exactly when that residue is missed by the final marks. At each prime choose at most one such class, updating the attainable masks on the three or five deleted sites. The first full cover gives the necessary cutoff. In every family **no** prime through its parent cutoff can cover **any** deleted parent site while preserving the final marks. Thus allowing changes in the old phases cannot help. Keep the old parent phases to clear all non-parent offsets, and use the new full cover to clear the deleted parent sites. This also proves sufficiency as a full wheel component; outside gaps already exceeded 18 in both parent wheels and deletion cannot shrink them.

| Parent cutoff | Relaxed 815 search nodes, no survivors | Cap-18 814 nodes | Cap-18 optima | Gap-relaxed 814 optima |
|---|---:|---:|---:|---:|
| 199 | 84 | 93 | 16 | 90 |
| 191 | 1661 | 1269 | 54 | 406 |

No primality heuristics or unverified search caps enter these two local maxima.

## Replay

```js

const b=7516913562279085376486218809473933880994312112488724970781985075394268931603874911n;
const primes=Array.from({length:820},(_,x)=>x).filter(x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,j)=>j+2).every(d=>x%d));
const crt=P=>Array.from({length:6909},(_,i)=>i).filter(x=>primes.filter(p=>p<=P).every(p=>(Number(b%BigInt(p))+x)%p));
const roots=[crt(199),crt(191)];
const cut=A=>{const R=[];let B=[];for(const x of A){if(B.length&&x-B.at(-1)>18){R.push(B);B=[];}B.push(x);}if(B.length)R.push(B);return R;};
function search(root,p0,target,physical){
 let nodes=0, branches=0;const finals=new Map(), starts={}, seen=new Set;
 const P=primes.filter(p=>p>p0&&p<=root.length);
 function go(A,j){
  if(A.length<target)return;
  const m=A.join();if(seen.has(m))return;seen.add(m);nodes++;
  let p,C;
  for(;j<P.length;j++){
   p=P[j];if(p>A.length)break;C=Array.from({length:p},()=>[]);
   for(const x of A)C[x%p].push(x);
   if(C.every(t=>t.length))break;
  }
  if(j===P.length||p>A.length){finals.set(m,A);return;}
  starts[p]=(starts[p]??0)+1;
  for(const R of C){
   if(R.length>A.length-target)continue;
   const D=new Set(R),B=A.filter(x=>!D.has(x));
   for(const C0 of physical?cut(B):[B])if(C0.length>=target){branches++;go(C0,j+1);}
  }
 }
 go(root,0);
 return {nodes,branches,starts,finals:[...finals.values()]};
}
function cutoff(A,Y,p0){
 const del=A.filter(x=>!Y.includes(x)),full=(1<<del.length)-1;
 let M=new Set([0]),need=0,old=[];
 for(const p of primes){
  const z=new Set(Y.map(x=>x%p)),g=new Map();
  for(let i=0;i<del.length;i++)if(!z.has(del[i]%p)){
   const s=del[i]%p;g.set(s,(g.get(s)||0)|(1<<i));if(p<=p0)old.push([p,del[i]]);
  }
  for(const x of [...M])for(const v of g.values())M.add(x|v);
  if(M.has(full)){need=p;break;}
 }
 return [need,old];
}

const canon=A=>A.slice().sort((x,y)=>x-y).join();
const D=[1566,3906,4008,4016,4712,5192,5702,5858];
for(const j of [0,1]){
 const p0=j?191:199,A=roots[j],root=A.length;
 const T=search(A,p0,815,false),C=search(A,p0,814,true),R=search(A,p0,814,false);
 const expected=new Set();
 for(const b of [3698,6536])if(!j){
  for(const d of D)expected.add(canon([1490,b,d]));
 }else for(const c of [2372,5052,5412]){
  for(const d of D)expected.add(canon([1490,1808,c,b,d]));
  expected.add(canon([1490,1518,c,b,3906]));
 }
 const h={};
 if(T.finals.length||C.finals.length!==expected.size||root!==(j?819:817)||R.finals.length!==(j?406:90))throw Error('counts');
 for(const Y of C.finals){
  if(Y[0]!==0||Y.at(-1)!==6908||cut(Y).length!==1)throw Error('physical');
  if(!expected.delete(canon(A.filter(x=>!Y.includes(x)))))throw Error('family');
  const [p,old]=cutoff(A,Y,p0); if(!p||old.length)throw Error('wheel transfer');
  h[p]=(h[p]||0)+1;
 }
 if(expected.size||h[229]!== (j?48:16)||(h[223]||0)!==(j?6:0))throw Error('threshold');
 console.log({p0,root,relaxed815nodes:T.nodes,physical814nodes:C.nodes,relaxed814nodes:R.nodes,families:C.finals.length,arithmetic:R.finals.length,h});
}
```
