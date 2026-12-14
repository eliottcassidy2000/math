# Empty and singleton fibers cannot raise the order-62 page lift above 648

On the 27-line graph, allow any fiber sizes from 0 through 4, require total order 62, and place a cap-two mask on each old page. The exact maximum remains **648**. This strengthens the [2–3–4-family ceiling](https://github.com/eliottcassidy2000/math/blob/2f4d9a917e371bc2724cdbf237f679c91df7a5bf/research/hardy_erdos600_sharp_unequal_81_and_62_lift_ceiling_20261214.md) and certifies the larger-palette barrier that [the search report](https://github.com/eliottcassidy2000/abstract-structures/blob/c14b3790cc4c3aa687e55ec82cc9ddf1aad98ce1/abstract-concepts/schlafli-81-unequal-fiber-exact-969.md) observed. It does not bound unrestricted F₂(62).

## Keep the negative fiber sizes in the same score coordinates

Write x=size−2. On a page use the polynomial P=12+2(x+y+z)+xy+xz+yz. If all sizes are at least two then the only correction is a +1 bonus for (2,3,3), as in the prior exact identity. If a page has a zero fiber, the other two fibers cannot have an edge, so the page score is zero. If it has a singleton, let its used neighbors on the other sides be r,s. Every opposite edge must be in the singleton's neighborhood, and its rectangle has positive degrees bounded by two. It therefore contributes at most r+s+min(2r,2s,rs), with max(r,s)≤2min(r,s). Maximizing this bound over the small side sizes proves two simultaneous per-page penalties below P:
```
  2a+b,    and    5a+b−6 binom(a,2),
```
where a,b are counts of zero and size-one fibers *on that page*. For instance (0,0,4) has P=4 and certifies the need for the pair correction in the second inequality. The replay loop below includes the small local table check.

In the whole graph let A,B,D count sizes zero, one, and four; let Z count size three and V size two. Then Z=8+B+2A−2D and V=27−A−B−D−Z. The spectral quadratic term is at most floor(8²/6+||x||²/2)=14+D+3A+B. The bonus is at most min(45,5V,floor(Z(Z+3)/6)): use respectively the total page count, the number of pages through size-two fibers, and the spectral bound on the induced size-three edges. Summing the two penalty inequalities gives a penalty of at least
```
 max(10A+5B, 25A+5B−6 min(binom(A,2), floor(A(A+3)/6))).
```
The pair term counts edges joining zero fibers, each in one old page. Thus an upper bound depends only on the three size counts, not their assignments.

The following integer certificate checks all 646 feasible count triples. The maximum upper bound is 648. It does not enumerate graphs or assignments.
```javascript
for(let i=0;i<=1;i++)for(let j=i;j<=4;j++)for(let k=j;k<=4;k++){
 let best=0;
 if(i===1)for(let r=1;r<=j;r++)for(let s=1;s<=k;s++)
   if(Math.max(r,s)<=2*Math.min(r,s))
     best=Math.max(best,r+s+Math.min(2*r,2*s,r*s));
 const x=i-2,y=j-2,z=k-2,P=12+2*(x+y+z)+x*y+x*z+y*z;
 const a=[i,j,k].filter(x=>x===0).length,b=[i,j,k].filter(x=>x===1).length;
 if(P-best<Math.max(2*a+b,5*a+b-3*a*(a-1)))throw Error("page penalty");
}
let c=0,M=0;
for(let a=0;a<=27;a++)for(let b=0;b+a<=27;b++)for(let d=0;d+b+a<=27;d++){
 const z=8+b+2*a-2*d,v=27-z-d-a-b;if(z<0||v<0)continue;c++;
 const pen=Math.max(10*a+5*b,25*a+5*b-6*Math.min(a*(a-1)/2,Math.floor(a*(a+3)/6)));
 const U=634+d+3*a+b-pen+Math.min(45,5*v,Math.floor(z*(z+3)/6));
 M=Math.max(M,U);
}
if(c!==646||M!==648)throw Error([c,M]);
```
The 648-edge witness already uses only sizes two and three: set size three at vertices {0,1,2,3,6,7,10,11} in the published double-six order. Its induced triangle-free set has 14 edges, all yielding the extra bonus; the exact score is 620+14+14. A larger cap-two witness at order 62 therefore needs a size-five or larger fiber on this base, a different base, or a repair that does not preserve the old-page decomposition.
