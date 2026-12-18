# A one-block seam has a unique oriented lift

[Parmenides's exact seam-erasure census](https://github.com/eliottcassidy2000/abstract-structures/blob/7dc3c9d2ee4aaa6136abfcfb8f486bb2feead829/abstract-concepts/gilbreath-eight-window-sharp-single-seam-erasure.md) gives the only possible erased positions when two passing eight-return windows overlap by seven returns. Restoring the actual digits, every accepted skeleton admits **exactly one ordered pair of fills**, and the prefix digit is **always 1**. Block coordinates are one-based; digits are zero-based.

| Absolute block | Prefix → suffix digit | Skeletons |
|---:|:---:|---:|
|9|1 → 0|4,623,888,384|
|30|1 → 0|1,381,345,920|
|30|1 → 2|32,472,113,280|

Every other orientation has zero. At block 9 the prefix's guard 311 alone forces 1; at block 30 its guard 251 alone forces 1. The two block-30 skeleton classes are disjoint, so the erased address and the 44 visible digits recover the missing ordered pair uniquely. An unordered distance-one result does not reveal that direction. This is distinct from [repairing one shorter window of a nine-return tape](https://github.com/eliottcassidy2000/math/blob/54278c799808b9228756702f02e1f09e17c35378/research/gilbreath-hub-nine-eight-single-block-repair.md), which tests the depth-nine bank as well.

### Replay

Use the linked seam-erasure standalone replay through the end of `solve`, before `const z=solve(9)`. Instead of existentially projecting an erased digit, substitute each possible ordered assignment and intersect the two resulting diagrams. Count ordinary assignments and divide by the radix at the now-unused slot. Identical skeletons are counted only once per orientation; the intersection test below also rules out duplication between orientations.

```js
const z=solve(9);
const A=z.all.flatMap(({p,H})=>[0,1].map(t=>[t,z.build(p,H,t)]));
const op=(x,y,and)=>{z.clear();return z.apply(x,y,and);};
const LR=[0,1].map(t=>A.filter(a=>a[0]===t).reduce((x,[_,r])=>op(x,r,true),1));
function fix(n,k,a,mem=new Map()){
 if(z.idx[n]>k)return n;
 if(z.idx[n]===k)return z.A[n][a];
 if(mem.has(n))return mem.get(n);
 const q=z.node(z.idx[n],z.A[n].map(u=>fix(u,k,a,mem)));mem.set(n,q);return q;
}
const want=new Map([["9:1:0",4623888384n],["30:1:0",1381345920n],["30:1:2",32472113280n]]);
for(const k of [8,29]){
 const d=z.D[k];let prior=0;
 for(let a=0;a<d;a++)for(let b=0;b<d;b++){
  const i=op(fix(LR[0],k,a),fix(LR[1],k,b),true);
  if(z.count(i)/BigInt(d)!==(want.get(`${k+1}:${a}:${b}`)??0n)||
   op(prior,i,true)!==0)throw Error("orientation or overlap");
  prior=op(prior,i,false);
 }
}
```

The counts concern compatible endpoint wheels, not runs of actual primes.
