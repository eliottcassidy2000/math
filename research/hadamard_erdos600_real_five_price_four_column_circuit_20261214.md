# A four-column circuit defeats basis support at the actual p=5 loss

Use the [completed physical four-center table](https://github.com/eliottcassidy2000/math/commit/b11122817b5d97ed406f7209375038cd945669ce) `5ℓ=(0,8,11,14,12)` and the [marked multi-quota decoder](https://github.com/eliottcassidy2000/math/commit/88c14d97c3f1e74d23014e5f3b62d68b2b3caff9). A nonzero scalar target takes only one port, but the basis-support analogue fails as soon as three independent quotas are present. The loss in this example is physical, not a synthetic price; the multiple quotas are marked constraints outside unrestricted #600.

Take four columns over F₅ with kernel spanned by (1,2,3,4), for example the matrix with rows (3,1,0,0), (2,0,1,0), (1,0,0,1). Choose the target of (1,1,1,1). All feasible vectors have the form (1,1,1,1)+t(1,2,3,4). For t≠0 the four coefficients are the four distinct residues 0,2,3,4, so their scaled loss is 37. The all-ones solution has scaled loss 32 and is the unique optimum. Thus all four columns are necessary although their rank is three. Disjoint copies force 4h active edges at rank 3h.

To realize the marked host physically, take four disjoint shore edges and put the same weight at both endpoints of a given edge in each quota row. This converts the associated total exactly into the stipulated linear combination of the edge labels. Pick strictly positive large widths with all four edge residues one, and use their actual quota totals as the target (with integer representatives for the coefficients). This label assignment is physically attainable by the central-chamber table; any competing physical assignment must at least satisfy the displayed residues. The unweighted total can also be fixed: the relation has coefficient sum zero mod 5, so it does not rescue a cheaper solution. Duplicate the construction in independent groups for the general rank example.

**There is no shorter circuit mechanism.** In any optimum with these prices, the used columns cannot have a linear dependence of length at most three. A zero column is immediate. For length two or three, let a be the nonzero labels and c a relation with full support. Among a+t c that delete at least one used coordinate, the best scaled price is always strictly below the original. Exhaustion over the finite residue lists gives maximal differences −4 at length two and −1 at length three. The four-column example gives +5. Thus the physical optimum forbids all projective collinear triples in its support, but not all circuits.

```js
const L=[0,8,11,14,12], want=[-4,-1,5];
for(let h=2;h<=4;h++){
 let best=-Infinity;
 for(let i=0;i<4**h;i++)for(let j=0;j<4**h;j++){
  const a=Array.from({length:h},(_,k)=>1+(i>>2*k&3));
  const c=Array.from({length:h},(_,k)=>1+(j>>2*k&3));
  const x=a.reduce((s,b)=>s+L[b],0);
  const y=Math.min(...[1,2,3,4].filter(t=>a.some((b,k)=>(b+t*c[k])%5===0))
    .map(t=>a.reduce((s,b,k)=>s+L[(b+t*c[k])%5],0)));
  best=Math.max(best,y-x);
 }
 if(best!==want[h-2])throw Error([h,best]);
 console.log(h,best);
}
```
