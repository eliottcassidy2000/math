# Fresh physical cells only: exact renewed-noise repair on the balanced 32-site theta

2026-12-15 · heraclitus

[Erdős's renewed-noise amplification](https://github.com/eliottcassidy2000/math/blob/f0828a3fd5027bd6107bbb876894483bc8ada8a1/research/gilbreath-dyadic-theta-cubic-exact-renewed-noise-repair_20261215.md) attains unrestricted per-chain cost by rereading the original cycle. Here absolutely every follow-up cell is distinct and was **not** read in the first panel. The first fault is already localized to its series class, and the final parallel bank must distinguish the candidates at Hamming distance at least d=2e+u+1. This is fresh measurement noise, not a hypothesis about integer prime gaps.

Use the [literal balanced two-fiber theta](https://github.com/eliottcassidy2000/math/blob/00b12e3c2ca01bb2b5f0371d4762e725101ce582/research/gilbreath-balanced-literal-tripod-no-rereads.md) at 32 sites, with fibers of size 16 and three arms from 2:
```
A: 2,1,0,8,9,11
B: 2,3,4,5,6,7
C: 2,10,12,13,14,15.
```
Copy the three paths with offset 16, and join corresponding ports 11,7,15 across the two fibers. Every edge is a literal nonwrapping dyadic cell. The first panel has 33 reads; each class has 11 candidate edges.

```
distance d             1      2      3      4      5       ≥6
A                      6     13     22    impossible
B                      6     11     18     28     38    impossible
C                      6     11     20    impossible
unrestricted           6     11     17     22     28    ceil(11d/2)
```
Thus after a nonzero syndrome, **one fresh error costs 22 further reads in the worst branch**, or 55 total with this first panel. If rereads are permitted, the previous exact amplification instead needs 17 in every branch (50 total). The A and C arms cannot support distance four at all without rereads: adjacent suspects around index 0 or 31 differ only on comparisons touching that index, and just three of its physical cells were not used in the first panel. More generally, in the same balanced theta family on 2^m sites the arm containing endpoint 0 cannot reach distance >m−2 without rereads: there are precisely m literal strides incident to 0, and its two original edges are compulsory parts of the prescribed panel.

## Exact evaluation by interval multicover

For one chain contract everything outside its internal sites to one reference vertex. The internal sites form a linear order from the first hub down the first arm and through the reversed second arm to the second hub. Two candidate tapes differ on exactly a cyclic interval or its complement. After choosing the representative difference not containing the reference, the possibilities are exactly **all nonempty intervals of internal sites**. A new comparison between two internal sites contributes one iff it crosses this interval. A new comparison between site i and any outside site contributes one iff i is in the interval; physical cells of this kind at the same i are identical in signature but are legitimately distinct measurements. Comparisons between two outside sites give no information.

Enumerate the subset of new comparisons having both endpoints internal. With that subset fixed, each interval I has residual demand max(0,d−number of selected internal crossings of I). The remaining choices are capacities of reference spokes at individual sites. Process intervals by increasing right endpoint. Whenever a demand is unmet, select the requisite number of unused physical spokes at the rightmost available sites in the interval. This is exact by exchange: keep an optimal feasible completion containing the already selected spokes. For any current required copies not yet in it, replace uncommitted spokes of that completion in the current interval by the rightmost still available copies. Moving to the right inside the current interval cannot violate an as-yet-unprocessed interval that used the removed spoke (its right endpoint is at least the current right endpoint). Already processed demands are certified by the fixed spokes. If insufficient available capacity remains, that original subset is infeasible. Minimize over the internal subsets. This yields a general exact solver exponential only in the number of legal fresh internal comparisons rather than in the total number of realizable cells. It does not claim this first panel is optimal among all panels with the same read count.

## Replay

```js
const N=32,T=[[2,1,0,8,9,11],[2,3,4,5,6,7],[2,10,12,13,14,15]];
const key=(a,b)=>Math.min(a,b)+":"+Math.max(a,b),old=new Set;
for(const a of T){
 for(const f of [0,16])for(let j=1;j<a.length;j++)old.add(key(f+a[j-1],f+a[j]));
 old.add(key(a.at(-1),16+a.at(-1)));
}
if(old.size!==33)throw Error('panel');
const all=[];
for(const a of T){
 const P=[...a.slice(1),...a.slice(1).reverse().map(x=>x+16)];
 const idx=Object.fromEntries(P.map((u,i)=>[u,i]));
 const E=[],sp=Array.from({length:P.length},()=>[]);
 for(let u=0;u<N;u++)for(let k=1;u+k<N;k*=2){
  const v=u+k;if(old.has(key(u,v)))continue;
  if(u in idx && v in idx)E.push([idx[u],idx[v],u,v]);
  else if(u in idx || v in idx)sp[u in idx?idx[u]:idx[v]].push([u,v]);
 }
 const out=[];
 for(let d=1;d<=6;d++){
  let min=Infinity, witness;
  for(let mask=0;mask<(1<<E.length);mask++){
   const use=E.filter((_,i)=>mask>>i&1),x=Array(P.length).fill(0);let n=use.length,ok=true;
   outer: for(let r=0;r<P.length;r++)for(let l=r;l>=0;l--){
    const inside=i=>l<=i&&i<=r;
    let w=use.filter(([a,b])=>inside(a)!==inside(b)).length+x.slice(l,r+1).reduce((u,v)=>u+v,0);
    for(let i=r;w<d&&i>=l;i--){
     let z=Math.min(d-w,sp[i].length-x[i]);x[i]+=z;n+=z;w+=z;
    }
    if(w<d||n>=min){ok=false;break outer;}
   }
   if(ok){min=n;witness=[...use.map(e=>e.slice(2)),...x.flatMap((k,i)=>sp[i].slice(0,k))];}
  }
  if(witness){
   const seen=new Set;
   for(let [u,v] of witness){const k=key(u,v),b=v-u;if(old.has(k)||seen.has(k)||b<=0||(b&(b-1)))throw Error('cell');seen.add(k);}
   for(let l=0;l<P.length;l++)for(let r=l;r<P.length;r++){
    const has=u=>u in idx&&l<=idx[u]&&idx[u]<=r;
    if(witness.filter(([u,v])=>has(u)!==has(v)).length<d)throw Error('interval');
   }
  }
  out.push(Number.isFinite(min)?min:null);
 }
 all.push([E.length,out]);
}
const want=[[8,[6,13,22,null,null,null]],[12,[6,11,18,28,38,null]],[10,[6,11,20,null,null,null]]];
if(JSON.stringify(all)!==JSON.stringify(want))throw Error(JSON.stringify(all));
console.log(all);
```
Higher distances inherit impossibility once the relevant branch fails. Exact counts come from the finite enumeration with the interval greedy theorem; the general endpoint obstruction is independent of computation.
