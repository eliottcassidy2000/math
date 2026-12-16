# Sixteen exact exterior-reserve cuts for two Schläfli footprints

The [partially covered exterior-hole flow](https://github.com/eliottcassidy2000/math/blob/5bd86e15b2708b90420480b957a0866379d519ac/research/ramanujan-erdos600-three-link-union-gap-and-exact-exterior-hole-flow.md) need not keep individual physical rows and columns when their lower bounds are uniform and there are two footprints. The reserve is an exact function of the two footprint dimensions and their two overlap sizes. This supplies a constant-size replacement for the wholly omitted strips inside the [three remaining isolated-page screens](https://github.com/eliottcassidy2000/math/blob/60f15be644d7a49a0e0bd909e02934fe3660e234/research/erdos600-order62-size29-isolated-unbalanced-page-screen.md); it is not a closure of those pages.

On an a×b board use footprints u×v and U×V with overlaps r rows and s columns. The four row classes, indexed by their two-bit membership mask, have sizes (a−u−U+r,u−r,U−r,r), and the four column classes have sizes (b−v−V+s,v−s,V−s,s). A row sees respectively (0,v,V,v+V−s) interior cells, and a column sees (0,u,U,u+U−r). For uniform hole floors ell per row and m per column, let R_i and C_j be the respective class sizes multiplied by the positive parts of the floor minus the interior count. Thus they are the most optimistic required exterior loads, obtained by charging every interior cell as a hole.

Denote row and column class sizes by n_i and m_j. The simultaneous reserve is exactly
```
sum_i R_i + sum_j C_j −
 min_{Z ⊆ {0,1,2,3}} [
   sum_{i not in Z} R_i
   + sum_j min(C_j, m_j * sum_{i in Z and (i & j)=0} n_i)
 ] .
```
As usual this is the exact reserve for the floors alone, a lower bound when only some interior cells can be holes.

**Why compression is lossless.** Exterior adjacency consists of complete class blocks for disjoint masks. Aggregate the bipartite overlap flow to class nodes with block capacity n_i m_j. Any individual matching gives a class flow. Conversely divide the aggregate block flow evenly over its individual edges; every individual row and column then respects its bound because both the floor and interior count are constant in a class. This gives a fractional individual flow of the same value, which can be replaced by an integral optimum by bipartite flow integrality. In a class-flow cut, once the source-side row classes Z are chosen, every column class can independently choose its cheaper side. This gives the sixteen-cut formula. The exterior reserve itself follows by counting cells that can simultaneously satisfy a row quota and a column quota.

On a 14×19 board with row floor 7 and column floor 6, take footprints 7×13 and 11×6 overlapping in four rows and no columns. They cover every row and column in projection, so the old wholly-omitted reserve is zero. Exactly seven rows in the second-only class see only six interior columns, forcing **seven** exterior holes. The formula gets seven without guessing which physical rows the two links use. If each of the four nonempty single-footprint widths already meets the corresponding floor, no partially covered row or column has a residual demand, and this refinement is identical to the wholly-omitted test.

```js

function unionReserve2(a,b,u,v,U,V,r,s,ell,m){
 const rows=[a-u-U+r,u-r,U-r,r],cols=[b-v-V+s,v-s,V-s,s],
   ri=[0,v,V,v+V-s],co=[0,u,U,u+U-r];
 const R=rows.map((n,i)=>n*Math.max(0,ell-ri[i]));
 const C=cols.map((n,j)=>n*Math.max(0,m-co[j]));
 const sum=X=>X.reduce((s,x)=>s+x,0);
 let nu=Infinity;
 for(let Z=0;Z<16;Z++){
  let cut=0;
  for(let i=0;i<4;i++)if(!(Z>>i&1))cut+=R[i];
  for(let j=0;j<4;j++){
   let n=0;for(let i=0;i<4;i++)if((Z>>i&1)&&!(i&j))n+=rows[i];
   cut+=Math.min(C[j],cols[j]*n);
  }
  nu=Math.min(nu,cut);
 }
 return sum(R)+sum(C)-nu;
}

if(unionReserve2(14,19,7,13,11,6,4,0,7,6)!==7)throw Error("reserve");
```
