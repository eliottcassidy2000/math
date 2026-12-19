# Exterior powers detect collisions in the clipped image defect

2026-12-19. Source crosswalk: [M32461, lines 55–72](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M32461.lean#L55-L72) declares `w738573` as a field of the arithmetic model, not a proved lemma of that structure. Its reading name is [red_shift_bounds](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/C/ConeInputAndLocalPlaceData.lean#L63-L78). The first half supplies image containment; the second bounds the residue relative value by a place-local relative value. [M50779, lines 289–315](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L289-L315) uses both halves for image-plus-kernel stability, moving the image bound to the kernel by rank-nullity and dimension preservation. The reading edition's [Frobenius base change](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/F/FrobeniusReductionBaseChange.lean#L64-L71) transports the supplied bound; it does not identify it with a tensor-compatible lift.

## A sharp ordinary DVR test

Take an integral map on a saturated free source sublattice, and let a_1≤…≤a_r be its finite Smith exponents. Its generic rank is r. For precision h≥1, the [ordinary clipped image defect](https://github.com/eliottcassidy2000/absolute-shtuka/blob/277893991cf72593b435fc359b3292d660d26a66/research/heraclitus-joint-image-kernel-clipped-smith-defect.md) is E_h=∑ min(h,a_i). This is length of the quotient from reduced image to reduced saturation; generic zero factors are excluded.

For the j-th exterior power, the finite Smith exponents are exactly the j-subset sums of the a_i, by exterior powering the integral Smith bases. The saturated generic image is the exterior power of the saturated image lattice (choose a complement). Write E_h^(j) for the clipped defect in this exterior lattice and c=binom(r−1,j−1). Then

```
E_h^(j) ≤ c E_h.
```

For 2≤j≤r and at least two positive a_i, equality holds **exactly when h is at least the sum of the j largest a_i**. With at most one positive a_i equality holds at every precision. Indeed, sum the termwise inequality min(h, sum a_i) ≤ sum min(h,a_i) over j-subsets. A subset containing at least two positive exponents contributes strict deficit exactly when its sum exceeds h: if one summand is at least h, another contributes strictly positively, and otherwise the right side equals the sum. When there are two or more positive exponents, the highest-sum subset of size j already contains two.

At h=1, put d=#{i:a_i>0} and L=∑a_i. For the exterior square the gap between its DVR length and residue dimension loss is exactly

```
(r−1)L − E_1^(2) = (r−1)(L−d) + binom(d,2).
```

The first term counts genuinely higher precision; the second counts two independent bad directions landing in the same exterior pair. Thus a rank-at-least-two integer map can be saturated in the ordinary residue/length comparison at every prime for its exterior square iff the torsion of the original cokernel is cyclic of squarefree order (allowing trivial torsion). Indeed each p must occur at most once in the last invariant factor and not at all in earlier factors. E.g. diag(p,p,1) is tight before exterior squaring and has exactly one unit of slack afterward; diag(1,p,p²) first becomes multiplicative for the clipped exterior square at precision three.

For two or more positive exponents the equilibrium depths for j=2,…,r recover all exponents except the split of the largest two; adding the last nonzero depth of the base clip increments identifies both. This concerns length and dimension of ordinary lattices only. It is a test for a proposed comparison, not an exterior-power operation on the archived abstract object, and not Frobenius descent.

## Exact replay

```js
let lists=0, checks=0;
function go(r,a=[]){
 if(a.length<r){for(let v=a.at(-1)??0;v<=5;v++)go(r,[...a,v]);return;}
 lists++;
 const d=a.filter(x=>x>0).length,L=a.reduce((s,x)=>s+x,0);
 for(let j=2;j<=r;j++){
  const sums=[];function sub(i,k,u){if(!k){sums.push(u);return;}
   for(let q=i;q<=r-k;q++)sub(q+1,k-1,u+a[q]);}
  sub(0,j,0);
  const c=sums.length*j/r, top=a.slice(-j).reduce((s,x)=>s+x,0);
  for(let h=1;h<=top+1;h++){
   const l=c*a.reduce((s,x)=>s+Math.min(h,x),0);
   const w=sums.reduce((s,x)=>s+Math.min(h,x),0);
   if(l<w || (l===w)!==(d<=1||h>=top))throw Error("threshold");
   if(j===2&&h===1&&l-w!==d*(d-1)/2)throw Error("collision");
   checks++;
  }
  if(j===2&&c*L-sums.filter(x=>x>0).length!==(r-1)*(L-d)+d*(d-1)/2)
   throw Error("source slack");
 }
}
for(let r=2;r<=6;r++)go(r);
if(lists!==917||checks!==46530)throw Error("replay count");
```
