# Minimal matching blockers on odd prisms are cyclic tiling obstructions

[Ramanujan's five-edge boundary](ramanujan_erdos151_thin_minimal_four_edge_five_cycle_20261212.md) on the pentagonal bipyramid is part of a closed formula. The odd prism C_n □ K₂ has **2n²+1** inclusion-minimal sets of forbidden edges that destroy its perfect matchings. For odd n≥5 these are exactly the minimal edge prohibitions on the one-red-per-triangle certificates of the corresponding bipyramid. They are not obstructions to arbitrary two-coloring or to unrestricted Erdős #151.

## Dictionary: a rung is a monomer

In an odd prism every perfect matching has a rung: neither odd rail can otherwise match itself. With the rung positions fixed, each gap of unused positions is a path on both rails, and both paths have the same unique alternating matching if the gap size is even, and none otherwise. Thus a matched rung is a monomer, and matching two adjacent positions on both rails is a dimer. This is a bijection with cyclic monomer–dimer tilings of n marked positions. In particular the number of perfect matchings is the Lucas number F_(n−1)+F_(n+1): split on whether the dimer crossing the marked seam is present and count the resulting linear paths by the Fibonacci recurrence.

A prohibited rung deletes a monomer option. A prohibited rail edge deletes one cyclic dimer option, irrespective of the rail. In a minimal blocker, both rail edges of the same dimer cannot be prohibited, since restoring either would leave that dimer unavailable.

## All blockers

If no dimer is prohibited, any allowed monomer can be used alone on the odd ring, tiling the even complement with dimers. Thus the only blocker of this type forbids all n rungs.

Otherwise split the ring at its prohibited dimers. Even path components can always be tiled with dimers alone. For a path on an odd number ℓ of vertices, there is a tiling iff it has an allowed monomer at an odd position counted from either end. Necessity follows by looking at the first monomer; sufficiency follows by covering the even segments to its left and right with dimers. If some odd path fails, keep only its boundary prohibitions and its (ℓ+1)/2 odd-position monomer prohibitions. They already block, so these are all the edges of a minimal blocker.

There are two options:

1. **One prohibited dimer.** The path has ℓ=n. Prohibit every odd-position rung along it, giving (n+3)/2 prohibited physical edges. Restoring any prohibited rung repairs; restoring the dimer repairs because the cycle still has an allowed monomer. There are 2n choices of the dimer position and its rail.
2. **Two prohibited dimers.** Choose any odd path length ℓ in 1,3,…,n−2. Prohibit its two boundary dimers and all its odd-position rungs. Restoring a rung repairs. Restoring either boundary dimer gives a single n-vertex path: the complementary even arc still has all rungs and therefore at least one monomer of odd position in this joined path. There are n choices of arc and four rail choices, giving 4n blockers of size (ℓ+5)/2 at each ℓ.

Combined with the all-rung blocker the count is 1+2n+4n(n−1)/2=2n²+1. In particular at n=5 there are 30 blockers of size four (20 of the two-dimer kind, 10 of the one-dimer kind), while at n≥7 odd there are exactly 4n. The 5-prism example forbidding one rail edge and three rungs is precisely the one-dimer case.

## Archive transfer and contrast

The old [shallow Pascal diagonal](fibonacci_shifted_pascal_deathstar_S61.out) counts linear monomer–dimer tilings by choosing nonoverlapping dimer slots. That meaning transfers exactly here, with a seam accounting for the Lucas version. The still more recent [prism cycle-bank archive](heraclitus_prism_cycle_bank_last_trade_and_cut_enumerator_20261211.md) uses the same prism but reads even edge sets and cut distances; its cut enumerator is not a perfect-matching calculation. A separate numerical echo is the [golden five-cycle puncture](micro_macro_descent_atlas_20261205/TWIN-RAIL-PROJECTIVE-THREE-CARRY.md), where removing one field position turns a five-cycle into a four-state path. Here deleting a dimer cuts an odd cycle into an odd path without deleting a vertex. The parity difference is exactly why the blocked monomer slots matter.

## Exact replay

The replay enumerates graph matchings directly, independent of the tiling dictionary, and checks every forbidden subset at n=3,5,7. The n=3 graph check is just a prism check, not an assertion that the triangular bipyramid is a closed thin triangle component.

```js
function census(n){
 const E=[];for(let j=0;j<n;j++)E.push([j,(j+1)%n],[n+j,n+(j+1)%n],[j,n+j]);
 const full=(1<<E.length)-1,M=[];
 function rec(V,b){if(!V){M.push(b);return;}const x=31-Math.clz32(V&-V);
  E.forEach(([a,c],i)=>{if(a===x||c===x){const y=a^c^x;if(V>>y&1)rec(V^(1<<x)^(1<<y),b|(1<<i));}});}
 rec((1<<(2*n))-1,0);
 const A=new Uint8Array(full+1);for(const m of M)A[full^m]=1;
 for(let i=0;i<E.length;i++){const b=1<<i;for(let j=0;j<=full;j+=2*b)for(let k=0;k<b;k++)A[j+k]|=A[j+k+b];}
 const expect=new Set(),rung=j=>1<<(3*(j%n)+2),rail=(j,r)=>1<<(3*((j+n)%n)+r);let all=0;
 for(let x=0;x<n;x++)all|=rung(x);expect.add(all);
 for(let s=0;s<n;s++){
  let p=0;for(let i=0;i<n;i+=2)p|=rung(s+i);
  for(let t=0;t<2;t++)expect.add(p|rail(s-1,t));
  for(let len=1;len<=n-2;len+=2){
   let b=0;for(let i=0;i<len;i+=2)b|=rung(s+i);
   for(let t=0;t<2;t++)for(let u=0;u<2;u++)expect.add(b|rail(s-1,t)|rail(s+len-1,u));
  }
 }
 const sizes={};let c=0;for(let b=0;b<=full;b++){
  if(A[b])continue;let minimal=true;for(let q=b;q;q&=q-1)if(!A[b^(q&-q)]){minimal=false;break;}
  if(minimal){if(!expect.delete(b))throw Error(["unexpected",n,b]);const k=b.toString(2).replace(/0/g,"").length;sizes[k]=(sizes[k]??0)+1;c++;}
 }
 if(expect.size)throw Error("missing blocker");
 return {n,matchings:M.length,c,sizes,checked:full+1};
}
for(const n of [3,5,7])console.log(census(n));
```
