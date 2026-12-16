# A fourteen–eight veto raises double-Gewirtz rational rank to 150

**Conditional on a Moore-57 edge with both Gewirtz marks.** The reshuffle rank is at least **150 over the rationals or reals**. This improves the [centered Gram bound of 136](https://github.com/eliottcassidy2000/math/blob/117130ab31ce57df070922b30ed1c3cfef0ccd21/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-136.md). The all-field bound is unaffected and graph existence is not decided.

## The two size classes cannot coexist in a named palette

In the full 56-slot Gewirtz group, an element with 14 fixed points and an element with 8 fixed points **always agree at some input**, even if their fixed sets are disjoint. The pinned generator replay verifies this on one representative of the 14 class against all 315 eight-fix elements. This suffices: the 120 fourteen-fix elements have distinct fixed sets, and the action on these sets is transitive, so they form one conjugacy class. Agreement of two permutations is unchanged by simultaneous conjugation.

Normalize a strip P to identity and compare with a star in which it is absent. The disjoint palette covers its 56 addresses. The overlap sizes with P lie in {1,2,4,6,8,14}, disregarding empty intersections. There is at most one overlap of size 14 by the [pairwise intersection census](https://github.com/eliottcassidy2000/math/blob/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5/research/moore57-seven-strip-palette-mixing-rank-at-least-72.md). If there is none, the squared overlap sum is at most 8·56=448. If there is one, the new veto forbids any overlap of size 8, since the two corresponding palette strips would not be disjoint. Now the squared sum is at most 14²+6·42=448 as well. Thus the old per-absent-star bound of 520 drops to 448.

## Centered Gram bound

Delete the m≤36 persistent blocks, where every remaining strip repeats in at most four stars by the [four-star cap](https://github.com/eliottcassidy2000/math/blob/6d49ecdd4645eac102a4ece9e869c3164ec2668e/research/moore57-double-gewirtz-strip-stabilizers-rational-rank-99.md). The residual matrix has N=56(55−m) rows and columns of sum 56. In its Gram matrix G the squared row norm is at most \(4\cdot3136+52\cdot448=35840\). The trace is 56N and the constant eigenvalue is 3136. Removing that eigenvalue before applying Cauchy–Schwarz, and restoring the m persistent blocks, gives
\[
m+1+
\left\lceil
\frac{(56N-3136)^2}{35840N-3136^2}
\right\rceil .
\]
The minimum over allowed m is 150, at m=36. For m≤34 it is at least 157; with the separate exclusion of 35 colors, ranks 150–156 would force 36 persistent colors and hence overlap 2,900.

## Exact replay

The generators are from the [pinned degree-56 GAP group](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165). The agreement test uses named slots, not cycle-type counts alone.

~~~js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");

const fx=p=>p.reduce((z,v,i)=>v===i?[...z,i]:z,[]);const G=all.map(p=>[p,fx(p)]),A=G.filter(([p,f])=>f.length===14),B=G.filter(([p,f])=>f.length===8);const M=new Set(A.map(([p,f])=>f.join(",")));const head=A[0][0];const orbit=new Set(all.map(p=>A[0][1].map(i=>p[i]).sort((x,y)=>x-y).join(",")));if(A.length!==120||M.size!==120||orbit.size!==120||[...orbit].some(x=>!M.has(x))||B.length!==315||B.some(([p])=>p.every((v,i)=>v!==head[i])))throw Error("group certificate");let best=Infinity,best34=Infinity;
for(let m=0;m<=36;m++){
 const n=56*(55-m),z=3136,den=35840*n-z*z;
 const lb=m+1+Math.floor(((56*n-z)**2+den-1)/den);
 best=Math.min(best,lb);if(m<=34)best34=Math.min(best34,lb);
}
if(best!==150||best34!==157)throw Error([best,best34]);
~~~
