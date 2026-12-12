# Named wrap recovery with unequal activities and missing marks

[The homogeneous covariance ranking](https://github.com/eliottcassidy2000/math/commit/4ff3cbe02645bcb21f18996980ab64629fe59b9a) does not extend to arbitrary positive activity at each physical cell. But the exact probabilities of visible configurations with at most two occupied marks recover more: adjacency in the contracted named wrap and the parity of each recovered gap. Erased marks can be treated as hidden cells.

## Reader

Consider a simple disjoint union of cycles with positive hard-core vertex weights. Ignore isolated hidden components and treat physical one- and two-cell wraps by their usual hard exclusion. On each component mark any subset of cells. Let z0, zi, zij be the probabilities that the visible occupied set is empty, {i}, or {i,j}, with unmarked cells unrestricted. Use the sign of
```
                     z0 zij − zi zj.
```
If the component has at least three visible marks, this is zero off consecutive visible pairs; for consecutive marks it is nonzero with sign (−1)^d, where d is the physical length of their gap without another visible mark. Across components it is always zero. Thus this one shared bank of sparse configuration probabilities recovers the named cycles up to reversal and reads even/odd gap lengths. In particular the product of the recovered signs around a marked component is its physical circumference parity. All tests are exact; no separation guarantee for approximate probabilities is assumed.

To prove the reader, pin all marks other than i,j to zero. This yields exactly the four table entries used in the determinant. A pinned zero cuts dependence through it. If there is one uninterrupted path of d edges, the endpoint table, up to positive diagonal and scalar factors, is a product of d copies of A=((1,1),(1,0)), interleaved with positive activity diagonals. Thus its determinant sign is (−1)^d and cannot vanish. If both paths are cut, the endpoint table factors as a product of two vectors. For a direct exclusion edge, the joint occupation weight is zero and both singleton weights are positive, as required.

## The sharp two-mark caveat

With exactly two marks on a component, its endpoint table is the entrywise product of the two path tables, up to positive rescaling. When both paths have length ≥2, their odds ratios multiply, so equal gap parity cannot cancel. A direct edge also cannot cancel. In particular an even physical width with equally spaced potential marks, even if some are erased, has no two-mark cancellation. Odd circumference can cancel: on C5 with weights (1,1,1,2,3), mark vertices 0 and 2. The unnormalized two-mark table in order 00,01,10,11 is (12,4,3,1). This factors, and gives the same *entire* visible law as two disjoint triangles with one unit-weight marked vertex each, the other weights (1,2) in the first triangle and (1,1) in the second. So an extra visible mark or an extra observable really is needed in this case.

Ordinary covariance rankings fail even without erasures. On C4 with weights (1,1,1,1/100), the pair (0,3) has covariance numerator −400 when the table is scaled by 100, while (0,2) has +10200 with the same total weight 502. The latter is twice as far yet has larger absolute covariance. The conditional determinant restores the correct adjacency because the alternate path is pinned out.

The determinant argument is the marked version of the earlier [weighted Lucas transfer splitting](https://github.com/eliottcassidy2000/math/commit/44f35c9a776733e53f362fcf3373ee7aed87bc4e): track a product of local matrices, not just its final unsigned count. No assertion about prime-gap arrays or positive-integer Collatz convergence follows.

## Exact replay

```js
const W=(w,i,j,M)=>{
 const L=w.length,t=[0,0,0,0];
 for(let x=0;x<(1<<L);x++){
  if(x&(x<<1)||((x&1)&&(x>>(L-1)&1)))continue;
  if(M.some(k=>k!==i&&k!==j&&(x>>k&1)))continue;
  let z=w[3]===0.01&&!(x>>3&1)?100:1;for(let k=0;k<L;k++)if(x>>k&1)z*=w[k]===0.01?1:w[k];
  t[2*(x>>i&1)+(x>>j&1)]+=z;
 }
 return t;
};
const sign=t=>Math.sign(t[0]*t[3]-t[1]*t[2]);
let checks=0;
for(let L=3;L<=8;L++)for(let mask=0;mask<(1<<L);mask++){
 const M=Array.from({length:L},(_,i)=>i).filter(i=>mask>>i&1);
 if(M.length<3)continue;
 const w=Array.from({length:L},(_,i)=>1+(i*i+mask)%5);
 for(let a=0;a<M.length;a++)for(let b=a+1;b<M.length;b++){
  const d=b===a+1?M[b]-M[a]:(a===0&&b===M.length-1?L+M[a]-M[b]:null);
  if(sign(W(w,M[a],M[b],M))!==(d===null?0:(-1)**d))throw Error([L,mask,a,b]);
  checks++;
 }
}
if(W([1,1,1,2,3],0,2,[0,2]).join()!=="12,4,3,1")throw Error("C5");
if(W([1,1,1,0.01],0,3,[0,3]).join()!=="300,2,200,0" ||
   W([1,1,1,0.01],0,2,[0,2]).join()!=="202,100,100,100")throw Error("C4");
if(checks!==2731)throw Error(checks);
```
