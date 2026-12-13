# A cube-tiling test for sparse mod-four interval flux: twelve reads at order eight

**Status:** Cited structural theorem of Hajós plus finite-exact order-eight certificate. For fixed nonadaptive subsets of the [signed interval-flux bank](https://github.com/eliottcassidy2000/math/blob/a4f65ac6e91a65544ad2efb59e76e9e9ae1b083d/research/sparse_interval_flux_mod_four_readout.md), **twelve reads are necessary and sufficient at order eight**. The previous range was 11–12. The finite search tests 10,302 banks by quotient elimination, not 2²¹ boards for every bank.

## Why a bank at the counting bound must tile a group

Write m=binom(n−1,2), and suppose m is odd. A bank with q=(m+1)/2 reads that could identify all boards has exactly one span-two query: by the inherited missing-span obstruction it has at least one; by output counting it cannot have two. Divide that query by two, now taking its output in Z/2. The other queries are in Z/4. Remove all known affine constants. Each chord contributes a fixed column v to the output group G=(Z/2)×(Z/4)^(q−1) if its bit is one. Thus the whole binary cube maps by sums of distinct columns; |G|=2^m. Injectivity is equivalent to a **unique factorization of every element of G** by the two-point sets {0,v}.

Apply the [finite abelian factorization theorem of Hajós](https://geodesic.mathdoc.fr/item/MZ_1942__47_168963/) (also stated precisely in [Corrádi, section 1](https://www.acta.hu/download.phtml?id=2269)): a unique factorization of a finite abelian group by cyclic subsets has a subgroup factor. Here that means a nonzero column of order two. It can be *any* such column, not a special choice: factoring by {0,v} is equivalent to all other factors uniquely tiling G/<v>. The equivalence follows because each choice of the other bits fills its entire two-element coset exactly once when the v-bit is allowed to vary. Repeat on the quotient. A zero column is a collision; no remaining nonzero order-two column also rules out a factorization by Hajós. If everything peels, recursive lifting gives a unique binary inverse.

This is an exact test and decoder for **counting-bound** banks, of polynomial arithmetic cost per bank. It does not assume that a smaller-than-full binary image in a larger group also tiles. It is therefore not a general decision procedure for all sparse fixed banks or for adaptive queries.

The code uses only elementary group-coordinate operations during peeling. A current group is recorded as a product of Z/2 and Z/4 coordinates. If the order-two column has a nonzero Z/2 entry, use that row to clear its other entries then discard the pivot row. Subtracting an even multiple of a Z/2 row from a Z/4 row is a valid homomorphism. If it has only Z/4 entries it has a 2 in some pivot row. Subtract that row from every other row where the column has value 2, then reduce the pivot row to Z/2. These are exactly the two quotient operations, not heuristic eliminations over a field.

## The order-eight test

There are 21 chord bits and 11 queries at the counting limit. Use the inherited obstruction to demand a query at each span; demand exactly one at span two as above. The replay enumerates all 10,302 such fixed banks. None peels. As controls it returns both order-four banks and independently reproduces the previously brute-forced order-seven exclusion, testing all 380 banks there. The inherited paired-row decoder gives 12 queries at order eight, proving the exact result.

The dictionary is a literal cube tiling, not just a drawing analogy: at the counting bound, lift the kernel of the integer sum-of-columns map to a sublattice of Z^m; the {0,1}^m representatives tile Z^m by this lattice exactly when the marked tournament is recovered. Quotienting by an order-two chord isolates a coordinate direction of this tile. It is a different use of tilings than planar pictures of the metagraph.

## JavaScript replay (Node.js)

```js
function audit(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const m=E.length,q=(m+1)/2;
 if(!Number.isInteger(q))throw Error("odd M required");
 const R=E.map(([i,j])=>E.map(([x,y])=>+(x===i&&y<=j)+ +(y===j&&x>=i)));
 function check(rows){
   const a=rows.map(i=>R[i].slice()), mod=rows.map(i=>E[i][1]-E[i][0]===2?2:4);
   for(let i=0;i<mod.length;i++)if(mod[i]===2)for(let j=0;j<m;j++)a[i][j]>>=1;
   const alive=Array(m).fill(true);
   for(let d=0;d<m;d++){
    let c=-1;
    for(let j=0;j<m;j++)if(alive[j]&&!mod.some((z,i)=>z===4&&(a[i][j]&1))){
       if(!mod.some((z,i)=>z&&a[i][j]))return false;
       c=j;break;
    }
    if(c<0)return false;
    let r=mod.findIndex((z,i)=>z===2&&a[i][c]);
    if(r>=0){
     for(let i=0;i<mod.length;i++)if(i!==r&&mod[i]&&a[i][c]){
      const v=a[i][c];for(let j=0;j<m;j++)if(alive[j])a[i][j]=(a[i][j]-v*a[r][j])&(mod[i]-1);
     }
     mod[r]=0;
    }else{
     r=mod.findIndex((z,i)=>z===4&&a[i][c]===2);
     if(r<0)throw Error("no pivot");
     for(let i=0;i<mod.length;i++)if(i!==r&&mod[i]===4&&a[i][c]){
      for(let j=0;j<m;j++)if(alive[j])a[i][j]=(a[i][j]-a[r][j])&3;
     }
     mod[r]=2;for(let j=0;j<m;j++)a[r][j]&=1;
    }
    alive[c]=false;
   }return true;
 }
 let cand=0,good=0,eg=null;
 const groups=Array.from({length:n},(_,s)=>E.flatMap(([i,j],k)=>j-i===s?[k]:[]));
 function dfs(s,left,rows){
  if(s===n){if(!left){cand++;if(check(rows)){good++;if(!eg)eg=rows.map(i=>E[i]);}}return;}
  const g=groups[s], lim=1<<g.length;
  for(let mask=1;mask<lim;mask++){
   const add=g.filter((_,i)=>mask>>i&1), rem=left-add.length;
   if((s===2&&add.length!==1)||rem<n-1-s||rem>(n-s-1)*(n-s)/2)continue;
   dfs(s+1,rem,rows.concat(add));
  }
 }
 dfs(2,q,[]);
 return {n,m,q,cand,good,eg};
}
for(const n of [3,4,7,8]) console.log(audit(n));
```
