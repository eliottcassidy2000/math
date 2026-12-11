# The five-prime 210R axis above its first member

For every prime R≥13 and every circumference with radical 2·3·5·7·R, the only stable primary Schur aliases are the old order-30 doublets, with signed difference P(z^(n/30)) up to translation and sign. The remaining prime R=11 on this axis is not decided here.

For R≥41 the [fixed-box prime threshold](https://github.com/eliottcassidy2000/math/commit/d6ad403a003a5c51e3f80dbe4b96ee4f12082666) already strips R. The inverse-cyclotomic probe also covers at least R=37. For the small interval use the exact capped relative-row cost. In all rows the common reading is over the 210-root field. Normalize the integer median to zero before measuring costs: this permutes the residues and rotates the common nonzero value. For each R-residue record the cheapest representation of each nonzero field value up to its cap C; charge C+1 if absent. The resulting relaxed lower bound is:

| R | cap | mixed lower bound | stable budget |
|---:|---:|---:|---:|
| 13 | 264 | 2750 | 2730 |
| 17 | 245 | 3582 | 3570 |
| 19 | 245 | 4074 | 3990 |
| 23 | 238 | 4932 | 4830 |
| 29 | 230 | 6174 | 6090 |
| 31 | 230 | 6636 | 6510 |
| 37 | 230 | 8022 | 7770 |

All entries now exceed the stable budget. For reference, at R=13 and cap C=260 the bound is 2718, and at R=17 and cap C=230 it is 3402; neither would certify the corresponding tower. The stronger caps above use exactly the same necessary test.

After stripping, keep the global occupation and both signed moments exactly as in the [marked divisor frame](https://github.com/eliottcassidy2000/math/commit/b19969948e40d1e42f5fdddc192eccecad3bf292). The [four-prime 210 ending](https://github.com/eliottcassidy2000/math/commit/95dae19cc69a33819c1782d9f6666fd75ab4a8b1) may then be applied at the enlarged physical stride, so every pure difference is precisely the dilated order-30 packet and passes the original winding test. This is not a classification of other five-prime supports or of raw Rule 30.

## Standalone replay

```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}
function bound(M,R,C){
 const F=cycl(M),d=F.length-1,B=[];
 const baseVec=Array(d).fill(0);baseVec[0]=1;let v=baseVec,max=1;
 for(let i=0;i<M;i++){
  B.push(v);const t=v.at(-1);v=[0,...v.slice(0,-1)].map((x,j)=>x-t*F[j]);
  max=Math.max(max,...v.map(Math.abs));
 }
 if(v.some((x,j)=>x!==baseVec[j]))throw Error("period");
 const rad=BigInt(2*max*(2*Math.ceil(C/R)+1)+1);
 const K=B.map(V=>V.reduceRight((s,k)=>s*rad+BigInt(k),0n));
 const total=new Map();let visits=0;
 for(let j=0;j<R;j++){
  const sites=[];for(let x=-C;x<=C;x++)if((x-j)%R===0)sites.push([Math.abs(x),K[(x%M+M)%M]]);
  sites.sort((a,b)=>a[0]-b[0]);
  const U=new Map();
  function rec(start,c,k){if(k&&c<(U.get(k)??Infinity))U.set(k,c);visits++;
   for(let i=start;i<sites.length;i++){
    const [w,z]=sites[i];if(c+w>C)break;
    rec(i+1,c+w,k+z);rec(i+1,c+w,k-z);
   }
  }rec(0,0,0n);
  for(const [k,c] of U)total.set(k,(total.get(k)??0)+C+1-c);
 }
 let most=0;for(const c of total.values())most=Math.max(most,c);
 return {M,R,C,lower:R*(C+1)-most,visits,keys:total.size,max};
}


for(const [R,C,L] of [[13,264,2750],[17,245,3582],[19,245,4074],[23,238,4932],[29,230,6174],[31,230,6636],[37,230,8022]]){
 const z=bound(210,R,C);if(z.lower!==L||L<=210*R)throw Error(JSON.stringify(z));console.log(z);
}
```
