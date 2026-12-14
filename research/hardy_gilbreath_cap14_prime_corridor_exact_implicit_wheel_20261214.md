# A bounded raw-gap prime corridor is not a bounded scalar fold

The [cap-seven scalar-fold hardness on a path](https://github.com/eliottcassidy2000/math/blob/aec93c8f51fc3545b994cd88948c61d1a34763cb/research/gilbreath_scalar_fold_unit_target_path_quotient_cap7_radius1_sat_20261214.md) concerns synthetic **drivers**, not raw gaps of consecutive primes. If half-gaps at the *top of a genuine prime cone* are bounded by seven, there is a uniform arithmetic length limit. The [rank-shift collar wheel](https://github.com/eliottcassidy2000/math/blob/46bca049c8c16fe0dda33793b555d0f6a5bc6867/research/gilbreath_rank_periodic_collar_exact_wheel_bottleneck_cycles_20261214.md) asks a different question with matched rank tracks. Here there is no shift or residue-word assumption.

**Result.** Every genuine prime corridor lying above 43 and having all gaps at most 14 contains at most **268 labels**. This is the exact maximum for the wheel consisting of all primes through 43, not a claim that 268 is realized by primes. The maxima at successive highest wheel primes 19,23,29,31,37,41,43 are **340,325,290,282,276,272,268**. In the actual primes below five million, restricting the start to >43, the longest observed corridor is shorter; that scan has no asymptotic force.

## Why implicit wheel refinement is exact

On a fixed wheel, list coprime sites cyclically in one period. A gap larger than 14 separates two maximal clean segments. Above the wheel primes all genuine prime sites lie in the survivor list. Skipping survivor sites only enlarges a gap, so a genuine prime corridor cannot straddle an existing break.

Adding a new prime l deletes one residue class from each existing segment modulo l. For a segment of the old wheel, all its copies are translations by the old wheel modulus. Since this modulus is a unit mod l, every deletion phase occurs on one of those copies. Apply the deletion to the representative segment, split on new gaps greater than 14, and keep the pieces. This produces exactly the maximal possible lengths without constructing the full enlarged modulus. Previously discarded intervals cannot reconnect; lengths only decrease. Recursing and pruning at the current best length is therefore sound. The CRT makes the selected phases jointly realizable in the **wheel** along a single copy of the parent segment, not necessarily in the primes.

In any fixed gap cap G, finiteness itself follows cheaply from repeating a run of at least G composite offsets, e.g. on translates of one factorial block. The point here is an exact wheel bound for the cap appearing in the synthetic comparison. The verdict does not apply to the right-edge driver sequence after folding: raw gaps may exceed 14 even when selected derived heights are capped by 7.

## Exact replay

```js
let W=1,A=[0];
for(const p of [2,3,5,7,11,13,17,19]){
 const B=[];
 for(let t=0;t<p;t++)for(const x of A)if((x+t*W)%p)B.push(x+t*W);
 W*=p;A=B;
}
const cut=A.findIndex((x,i)=>i+1<A.length&&A[i+1]-x>14);
if(cut<0)throw Error("no break");
const base=[];let a=[];
for(let j=1;j<=A.length;j++){
 const i=(cut+j)%A.length,x=A[i]+(cut+j>=A.length?W:0);
 a.push(x);
 if((i+1<A.length?A[i+1]:A[0]+W)-A[i]>14){
  if(a.length>=180)base.push(a);a=[];
 }
}
base.sort((a,b)=>b.length-a.length);
if(base[0].length!==340)throw Error("base");
const ps=[23,29,31,37,41,43],want=[325,290,282,276,272,268];
for(let n=1;n<=ps.length;n++){
 let best=179;
 function go(A,j){
  if(A.length<=best)return;
  if(j===n){best=A.length;return;}
  const p=ps[j],next=[];
  for(let t=0;t<p;t++){
   let a=[],last=null;
   for(const x of A)if((x+t)%p){
    if(last!==null&&x-last>14){if(a.length>best)next.push(a);a=[];}
    a.push(x);last=x;
   }
   if(a.length>best)next.push(a);
  }
  next.sort((a,b)=>b.length-a.length);
  for(const a of next)go(a,j+1);
 }
 for(const A of base)go(A,0);
 if(best!==want[n-1])throw Error([n,best]);
}
const lim=5000000,S=new Uint8Array(lim),P=[];
for(let p=2;p<lim;p++)if(!S[p]){
 if(p>43)P.push(p);
 if(p*p<lim)for(let j=p*p;j<lim;j+=p)S[j]=1;
}
let best=0,u=0,win=[];
for(let j=0;j<P.length;j++){
 if(j&&P[j]-P[j-1]>14)u=j;
 if(j-u+1>best){best=j-u+1;win=[P[u],P[j]];}
}
console.log(want,best,win);
```

Pruning initial segments shorter than 180 is valid because all reported maxima exceed that threshold, each with a witness found in the loop. This is a hard boundary on **raw bounded-gap prime realization** only, not on folded scalar hardness or Gilbreath's conjecture.
