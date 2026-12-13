# Two registered seams: a zigzag cut and exact criterion for involutions

In an odd n×n marked block, n=2r+1≥3, omit the identity diagonal and a second permutation seam π. Let m be the number of moved indices and b the number of cycles of length at least three in π. The remaining comparisons can be partitioned into r named path layers whenever
```
                         m−b ≥ r.
```
They cannot be partitioned into r layers if m<r. Thus for **every involutory registration**, and not just reversal, the sharp criterion is **at least r moved indices**. If the criterion fails for an involution, the exact count is r+1. For unrestricted π, the cases r≤m<r+b are not classified here.

This extends the [identity-and-perpendicular seam construction](https://github.com/eliottcassidy2000/math/commit/5be0268f5e01c1b925ba282e3966853b296e5876). It is a graph-support statement in the [named path-layer model](https://github.com/eliottcassidy2000/math/commit/82ed7e8ae5740fd34278112a440cf15153430bff), not a precision statement about the unmarked tournament product.

## Crown cycles and the mirrored zigzag

Label both address sides by Z/nZ, so the first seam is the identity. The crown's nonzero cyclic shifts pair as {2j−1,2j}, j=1,…,r. Each pair forms one Hamilton cycle because the shifts differ by one. It suffices to cut from each cycle one comparison of the second seam.

Take the zigzag list of the n underlying address labels
```
0, 2r, 1, 2r−1, 2, 2r−2, …, r.
```
The directed differences of its edges modulo n are all even. The first r are the r different even residues, and the second half repeats the first half in reverse order. Reflection pairs the two occurrences of each cycle label.

Select one edge per reflected pair. The resulting directed path components can have **any prescribed composition of r** into lengths: write a binary word of length r having those alternating run lengths, then append its reverse complement. Take edges marked 1. The midpoint is a break. Each run of 1s in the first half contributes its path directly; each run of 0s contributes its matching path in the reflected half. This is a direct construction; no unproved graceful-labeling assertion enters.

## Transpositions buy two cuts each

Let a be the number of transpositions and t=min(a,⌊r/2⌋). Assign t transpositions to the disjoint first t even-index zigzag edges (edge indices 0,2,…,2t−2, starting at zero). Use both directions of each. A forward difference 2j and its reverse n−2j belong to classes j and r−j+1, respectively. These cuts account for the t largest and t smallest classes.

The central zigzag segment, from vertex position 2t through 2r−2t, avoids those transpositions' endpoints. Its first half contains each of the remaining r−2t classes once, and the reflection repeats them. In the unused cycles of π there is a directed linear forest of up to (m−a−b)−t edges: from each unused nontrivial cycle one may take a path of any length up to the cycle length minus one. If m−b≥r and a≤⌊r/2⌋, this budget is at least r−2t. If a>⌊r/2⌋, then r−2t is at most one and an unused transposition supplies it if needed.

Use the mirrored-word construction to put those paths in the central segment, matching each directed comparison to a cut. Assign unused labels arbitrarily. Cut the r crown Hamilton cycles at the chosen omitted comparisons, and then discard any additional second-seam edges. The resulting r path forests are exactly the retained support.

## Sharpness and unresolved cases

There are n(n−1)−m remaining comparisons. Each path forest on 2n vertices has at most 2n−1 edges. Thus r layers require m≥r. Whenever the construction applies, r layers are also optimal: at any row there are at least n−2=2r−1 remaining comparisons. If m<r the usual r+1-layer cover of the full square supplies the matching upper bound. With involutions b=0, this settles all registrations. For example, at width 9 one transposition is insufficient, while any two transpositions suffice even if the other five indices are fixed. The unknown strip for general registrations has width at most the number of long cycles.

## Exact replay

The following checks every applicable relative cycle type through n=29. Row and column labels can be simultaneously relabeled, so one test per cycle type suffices for this construction.

```js

const mod=(a,n)=>(a%n+n)%n;
function layers(lengths){
 const n=lengths.reduce((a,b)=>a+b,0),r=n>>1;
 let k=0, cycles=lengths.map(l=>Array.from({length:l},()=>k++)), pi=new Int32Array(n);
 for(const C of cycles)C.forEach((x,i)=>pi[x]=C[(i+1)%C.length]);
 const swap=cycles.filter(C=>C.length===2);
 const m=cycles.reduce((v,C)=>v+(C.length>1?C.length:0),0), b=cycles.filter(C=>C.length>=3).length;
 if(m-b<r)return null;
 const t=Math.min(swap.length,r>>1), c=r-2*t;
 const zig=Array.from({length:n},(_,i)=>i%2?2*r-(i>>1):i>>1);
 const lab=new Int32Array(n).fill(-1), used=new Set(),cut=new Map();
 const set=(x,z)=>{if(lab[x]>=0&&lab[x]!==z)throw Error("inconsistent lab");lab[x]=z;used.add(z);};
 const add=(x,y)=>{
   if(pi[x]!==y)throw Error("not a seam edge");
   const d=mod(lab[y]-lab[x],n),j=Math.ceil(d/2);
   if(!d||cut.has(j))throw Error([d,j]);cut.set(j,[lab[x],lab[y]]);
 };
 for(let i=0;i<t;i++){
  const [x,y]=swap[i];set(x,zig[2*i]);set(y,zig[2*i+1]);add(x,y);add(y,x);
 }
 const parts=[];
 let kleft=c;
 const skip=new Set(swap.slice(0,t));
 for(const C of cycles)if(kleft&&C.length>1&&!skip.has(C)){
  const l=Math.min(kleft,C.length-1);parts.push(C.slice(0,l+1));kleft-=l;
 }
 if(kleft)throw Error("missing path edges");
 let w=[];
 for(let i=0;i<parts.length;i++)w.push(...Array(parts[i].length-1).fill(i%2?0:1));
 w=w.concat(w.slice().reverse().map(x=>1-x));let partsSeen=0;
 for(let i=0;i<w.length;){
  if(!w[i]){i++;continue;}
  let j=i;while(j<w.length&&w[j])j++;
  // First-half runs use their original order; second-half runs are reversed.
  let index=0;
  if(i<c){while(parts.slice(0,index+1).reduce((u,v)=>u+v.length-1,0)<=i)index++;}
  else {const first=w.length-j;while(parts.slice(0,index+1).reduce((u,v)=>u+v.length-1,0)<=first)index++;}
  const P=parts[index];if(P.length!==j-i+1)throw Error([P,i,j]);
  P.forEach((x,a)=>set(x,zig[2*t+i+a]));for(let a=1;a<P.length;a++)add(P[a-1],P[a]);
  partsSeen++;i=j;
 }
 if(partsSeen!==parts.length||cut.size!==r)throw Error("missing cut");
 const spare=zig.filter(z=>!used.has(z));for(let x=0;x<n;x++)if(lab[x]<0)lab[x]=spare.pop();
 const rev=new Int32Array(n);for(let x=0;x<n;x++)rev[lab[x]]=x;
 const out=[];
 for(let j=1;j<=r;j++){
   const L=[],[x0,y0]=cut.get(j);
   for(let x=0;x<n;x++)for(const d of [2*j-1,2*j]){
     const y=(x+d)%n;
     if(x===x0&&y===y0)continue; // the cut itself is on the omitted seam
     const X=rev[x],Y=rev[y];if(pi[X]!==Y)L.push([X,Y]);
   }
   out.push(L);
 }
 return {pi,out};
}
function check(lengths,G){
 const n=G.pi.length,used=new Uint8Array(n*n);
 for(const L of G.out){
  const deg=new Uint8Array(2*n),p=Int32Array.from({length:2*n},(_,i)=>i),root=x=>p[x]===x?x:p[x]=root(p[x]);
  for(const [x,y] of L){
   if(x===y||G.pi[x]===y||used[n*x+y]++||++deg[x]>2||++deg[y+n]>2||root(x)===root(y+n))throw Error(lengths);
   p[root(x)]=root(y+n);
  }
 }
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)if(!!used[n*x+y]!==(x!==y&&G.pi[x]!==y))throw Error(lengths);
}
let checked=0;
function partitions(n,B=[],lo=1){
 if(!n){const G=layers(B);if(G){checked++;check(B,G);}return;}
 for(let l=lo;l<=n;l++)partitions(n-l,B.concat(l),l);
}
for(let n=3;n<=29;n+=2)partitions(n);
if(checked!==12017)throw Error(checked);

```
