# Exact height counts for marked automorphism towers via conflicting spines

The [marked one-tag carry rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md) merges r copies of an arity type v into (r,v), simultaneously, and only binary merges occur after the first turn. The [minimum-leaf classification](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) and [padding-gap law](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md) count the first regime. Here is a coefficient formula for the **entire exact-height distribution**, and a simple expression after the ternary threshold.

## A certificate at arbitrary height

Write w(v) for the product of the entries of v, with w(empty)=1. For h≥2 a spine (v,r,h), r≥2, prescribes exactly r original copies of v and exactly one original copy of each type
```
(r,v), (2,r,v), ..., (2^(h−2) as a prefix,r,v).
```
Here a binary prefix of length j means j separate entries 2. Its total leaf cost B is r w(v) 2^(h−1).

The tower has height at least h iff at least one such prescription is satisfied. Trace a merger at step h back through a copy made at the previous step. The remaining input of every merger after step 1 is parked from the beginning: the newly produced input has a unique suffix source, and any suffix can be merged only once. The latter follows inductively by arity length: the empty type has no input; originals of any type either merge at step 1 or leave at most one parked copy to receive the one possible output of its suffix. This also proves sufficiency: the designated singleton at each rung has no other source with which it could merge ahead of schedule. A 2 in an arity list is part of its type, not merely part of its weight.

Two distinct prescriptions are compatible iff their sets of prescribed types are disjoint. Common start with different r is incompatible. A start shared with any parked type is incompatible (multiplicities ≥2 and 1). If parked words coincide, an equal-length leading prefix makes the spines identical; for unequal prefix lengths, cancelling the common initial 2s makes one start a parked type of the other. Thus no compatible prescriptions overlap, even when different types have the same number of leaves.

Let A(z)=∏_v(1−z^w(v))^−1. A spine s of cost B_s and support S_s has factor
```
q_s(z)=z^B_s ∏_{v in S_s}(1−z^w(v)).
```
If I ranges over nonempty collections of pairwise disjoint spines at height h, then
```
# height ≥ h at L = [z^L] A(z) Σ_I (−1)^(|I|+1) ∏_{s in I} q_s(z).
```
This is ordinary inclusion–exclusion on the first-stage multiset. All coefficients require only finitely many types and spines. Subtract the h+1 formula for exact height. Equivalently the sum is one minus the independence polynomial of the spine conflict graph evaluated at vertex weights −q_s. This does not address cycles of arbitrary centerful groups.

## The next regime, without inclusion–exclusion

For 2^h≤L<2^(h+1), a spine must start with empty type and r=2 or r=3: a nonempty type already has w≥2, and the starting cost would be at least 2^(h+1). The two possibilities are mutually exclusive since they prescribe different singleton counts. Write P_(r,h)(z) for the Euler product over all types except the empty type and the parked words (2 repeated j,r), 0≤j≤h−2. The exact number of height-h multisets is
```
[z^(L−2^h)] P_(2,h)(z) + [z^(L−3·2^(h−1))] P_(3,h)(z),
```
interpreting negative coefficients as zero. Height at least h is exact in this range. For h=3 and L=8,...,15 the counts are 1,0,0,1,2,1,5,2. At the first ternary threshold for h≥3, the count gains exactly one additional contribution over binary-spine padding. The full independence polynomial above also counts competing spines once they can coexist.

## Literal multiset replay
```js
const B=23;
const lists=[[]];
for(let i=0;i<lists.length;i++){
 const v=lists[i],w=v.reduce((a,b)=>a*b,1);
 for(let m=2;m*w<=B;m++)lists.push([m,...v]);
}
const wt=v=>v.reduce((a,b)=>a*b,1);
const count=Array.from({length:B+1},()=>Array(8).fill(0));
let states=0;
function height(m){
 let h=0;
 while(true){
  let q=new Map(),change=false;
  for(const [v,c] of m){
   const w=c===1?v:String(c)+(v?","+v:"");
   q.set(w,(q.get(w)||0)+1);if(c>1)change=true;
  }
  if(!change)return h;
  m=q;h++;
 }
}
function go(start,remain,m){
 if(remain===0){const h=height(m);count[weight][h]++;states++;return}
 for(let i=start;i<lists.length;i++){
  const w=wt(lists[i]),v=lists[i].join(",");
  if(w>remain)continue;
  const c=m.get(v)||0;m.set(v,c+1);
  go(i,remain-w,m);
  if(c)m.set(v,c);else m.delete(v);
 }
}
let weight;
for(weight=1;weight<=B;weight++)go(0,weight,new Map());
function coefficient(r,h,D){
 if(D<0)return 0;
 const excluded=new Set([""]);
 for(let j=0;j<=h-2;j++)excluded.add([...Array(j).fill(2),r].join(","));
 const q=[1,...Array(D).fill(0)];
 for(const v of lists)if(!excluded.has(v.join(","))){
  const w=wt(v);for(let j=w;j<=D;j++)q[j]+=q[j-w];
 }
 return q[D];
}
for(let n=1;n<=B;n++)for(let h=2;h<=Math.floor(Math.log2(n));h++){
 const a=2**h, possible=n===a||n>=a+3||h===2&&n===6;
 if((count[n][h]>0)!==possible)throw Error("spectrum");
 if(n<2*a&&count[n][h]!==coefficient(2,h,n-a)+coefficient(3,h,n-3*a/2))throw Error("series "+n+" "+h);
}
function bySpines(n,h){
 const sp=[];
 for(let i=0;i<lists.length;i++){
  const v=lists[i],sz=wt(v);
  for(let r=2;r*sz*2**(h-1)<=n;r++){
    const keys=[v.join(",")];
    for(let j=0;j<h-1;j++)keys.push([...Array(j).fill(2),r,...v].join(","));
    sp.push([r*sz*2**(h-1),keys]);
  }
 }
 const U=new Set();
 function sum(i,b,d){
   let ans=0;
   if(d){const q=[1,...Array(n-b).fill(0)];
     for(const v of lists)if(!U.has(v.join(","))){const w=wt(v);for(let j=w;j<=n-b;j++)q[j]+=q[j-w];}
     ans+=(d&1?1:-1)*q[n-b];
   }
   for(let k=i;k<sp.length;k++){
     const [w,s]=sp[k];if(w+b>n||s.some(x=>U.has(x)))continue;
     for(const x of s)U.add(x);ans+=sum(k+1,b+w,d+1);for(const x of s)U.delete(x);
   }return ans;
 }
 return sum(0,0,0);
}
for(let n=1;n<=B;n++)for(let h=2;h<=Math.floor(Math.log2(n));h++){
 const expected=count[n].slice(h).reduce((x,y)=>x+y,0);
 if(expected!==bySpines(n,h))throw Error("inclusion-exclusion "+n+" "+h);
}
console.log({states, height3:count.slice(8,16).map(x=>x[3]),height4:count.slice(16,24).map(x=>x[4])});
```
The replay counts 22,554 starting multisets through 23 leaves and checks the one-tag spectrum, the two-start coefficient formula, and the spine inclusion–exclusion independently against literal parallel merging.
