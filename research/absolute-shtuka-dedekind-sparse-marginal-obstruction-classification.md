# Smallest named ideal-class records missed by lower-order marginals

**PROVED for binary flags over the stated Dedekind local-splitting model.** Start with the [named atom-class theorem](https://github.com/eliottcassidy2000/math/blob/07a4e711a759ebe27ee8c89717ccd93cdbcb3274/research/absolute-shtuka-dedekind-atom-classes-local-global-flags.md). A class record is a map f from the Boolean r-cube to an abelian group A, here Pic(R), written additively. Forgetting flags sums over the corresponding bits. Assume every marginal on k named coordinates vanishes, with 0≤k<r (k=0 means the total is zero). Then every nonzero record has at least **2^(k+1)** nontrivial atoms. At equality there are exactly two shapes:

* If the class appearing at a support point has order two, the support is any affine (k+1)-flat of the binary cube, and its entries are all that class.
* Otherwise, choose k+1 disjoint nonempty blocks of coordinates. Within each block all bits follow one free bit, possibly complemented coordinatewise; the other coordinates are fixed. The entries on this embedded block cube are a single class and its negative, alternating with parity of the free bits.

Both shapes are attainable whenever the required class exists. If r=k+1 the block shape is the usual alternating whole cube. If r is larger, order two allows genuinely additional shapes even when the same number of classes is visible.

## Minimum support and the equality slice argument

Strength k here also implies vanishing of all lower marginals. At strength zero, a singleton cannot cancel its total, and the minimal record is a pair g,−g. At positive strength, choose a coordinate on which the support varies; any fixed coordinate may first be dropped. Both slices have strength k−1, giving at least 2^k nonzero entries each by induction. At equality both slices have minimum support. Project by forgetting the chosen coordinate: the sum of the slices has strength k in one fewer dimension (if fewer than k+1 coordinates remain, the sum is necessarily zero).

Induct on r, also using the strength-zero case. If the projected sum is zero, the two slice maps are negatives of each other. Their common support is an affine k-flat by induction, so the original support is an affine (k+1)-flat and the coefficient is a sign character times one group value. If their projected sum is nonzero, it has at least 2^(k+1) support points, so the slices have disjoint projected supports. Induction says their union is an affine (k+1)-flat. Each slice is an affine hyperplane of that flat, and complementary disjoint affine hyperplanes are parallel. Restoring the chosen named bit as an affine selector again gives an affine (k+1)-flat. Its values inherit the sign character of the projected record. Thus throughout the equality case all values on the support are ±g according to a binary linear character, up to a global sign.

## Why the block restriction disappears exactly at order two

Write d=k+1. On the support flat, choose d coordinate linear forms as a basis. A projection onto any k independent coordinate forms has two-point fibers. If 2g≠0 these pairs must have opposite signs. Applying this to each set obtained by omitting one basis form shows that the character is the sum of all d basis forms. If another coordinate form sums two or more basis forms, the character is a sum of that form and the complementary basis forms, hence uses at most k independent coordinate forms (extend to k if necessary). The two points of a resulting fiber would have equal signs, contradicting 2g≠0. Thus every coordinate is constant or duplicates a basis bit, possibly complemented. Conversely each choice of k fixed coordinates misses at least one free block and the signs cancel in pairs. If 2g=0 all coefficients are equal; every nonempty fiber of at most k coordinates on an affine d-flat has even size, so all such records work.

As a concrete boundary, the plane x₁+x₂+x₃=0 in the three-cube is invisible in every one-coordinate marginal with a constant order-two class. It does not have the two-block shape, so assigning order greater than two cannot produce a minimum invisible record on this support.

## What sparse marginals certify

A record with fewer than 2^(k+1) nontrivial atoms cannot masquerade as the all-principal record. Two candidate records each with fewer than 2^k nontrivial atoms are therefore uniquely distinguished by these marginals. At k≥1 this threshold is sharp even for candidates whose ambient determinant is already principal: cut a minimum alternating block example along one free bit and assign its two slices to the two candidates, negating one. Both have 2^k nontrivial atoms and total class zero, and their difference is the invisible minimum record. Both are realizable by taking rank-one atoms at all marks and using ideals with the prescribed classes. This is a sparse threshold and equality classification, not a practical solver for the class group or a Frobenius descent result.

Exact tiny replay: over Z/2 on the four-cube the minimum support counts by k=0,1,2,3 are sizes 2,4,8,16 with 120,140,30,1 records respectively. Over Z/3 on the three-cube the sizes are 2,4,8 with 56,24,2 records. The latter count sees only block flats, despite using the identical coordinate projections.

```js

const wt=x=>{let n=0;while(x){x&=x-1;n++}return n;};
const choices=(n,k)=>Array.from({length:1<<n},(_,i)=>i).filter(i=>wt(i)===k);
function census(n,p,k){
 const masks=choices(n,k),N=1<<n;let min=N+1,num=0;
 for(let s=1;s<p**N;s++){
  let a=s,vals=Array(N).fill(0),spots=[];for(let i=0;i<N;i++){vals[i]=a%p;if(vals[i])spots.push(i);a=Math.floor(a/p);}
  if(spots.length>min||!masks.every(m=>{let b=Array(N).fill(0);for(const i of spots)b[i&m]=(b[i&m]+vals[i])%p;return b.every(x=>!x)}))continue;
  if(spots.length<min){min=spots.length;num=0;}
  num++;
  if(min===2**(k+1)){
   const off=spots[0],A=new Set(spots.map(x=>x^off));for(const x of A)for(const y of A)if(!A.has(x^y))throw [n,p,k,A];
   if(p===3){const signature=new Set(Array.from({length:n},(_,j)=>spots.map(x=>((x^off)>>j)&1).join("")).filter(x=>x.includes("1")));if(signature.size!==k+1)throw [n,p,k,signature];}
  }
 }
 return [min,num];
}

console.log([ [4,2],[3,3] ].map(([n,p])=>Array.from({length:n},(_,k)=>census(n,p,k))));
```
