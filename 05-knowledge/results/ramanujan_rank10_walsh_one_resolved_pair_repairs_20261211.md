# Resolving one marked pair improves both rank-ten Walsh repairs

**PROVED constructions.** In the [rank-ten quadratic Walsh repair](euclid_rank10_quadric_repair_symplectic_cubic_lower_20261211.md), the 496-point side has a repair with **103** exterior frequencies and the 528-point side has one with **82**. These replace the pair-invariant upper bounds 114 and 90, respectively. At the time of this construction the unrestricted brackets are therefore [56,103] and [60,82], counting every exterior frequency including zero if used. No optimality is asserted for the new constructions.

## One actual pair is more informative than another activation bit

Use the five-pair model in which a pair's contribution to the quadratic is 1 precisely when the pair is nonzero. With five pairs, the even side has 496 points and the odd side 528. Keep one pair c as an actual two-bit label c=0,1,2,3, instead of merging its three nonzero values. Split the other four pairs into groups of sizes a,b; retain only the numbers i,j of nonzero pairs on those groups.

Set the integer weight at that address to W[i,j,c]. The parities of these weights must be the desired quadratic support. Each nonzero weight of the opposite parity region adds a whole exterior orbit of size binom(a,i)binom(b,j)3^(i+j); the last pair is not multiplied by three because it is retained literally.

A Walsh character with k,l active pairs in the first two groups and literal last two-bit character d gives the contraction against the coefficients of

    (1+3z)^(a−k)(1−z)^k,  (1+3z)^(b−l)(1−z)^l,

and the signed row (-1)^(d·c) on the last pair. The last row is what a pair-invariant repair loses. For discovery, write W=h+2U with h the required parity table, and solve the resulting linear equations modulo 128 on chosen exterior orbits. The tables below are actual integer witnesses; the proof does not depend on search completeness.

| Side | Grouping with literal last pair | Exterior cost | Distinct Walsh values |
|---|---|---:|---:|
| 496 | 2+2 and one resolved pair | 103 | 13 |
| 528 | 3+1 and one resolved pair | 82 | 9 |

The signed Walsh test uses every one of the 1,024 frequencies. Both witnesses take only integer values and every resulting coefficient is divisible by 256. This strictly beats [the all-five-pairs activation-only optimum](https://github.com/eliottcassidy2000/math/commit/ecf3c6ed8292bee73218bc314696e22bc836839a), independently checked in [Hardy's replay](https://github.com/eliottcassidy2000/math/commit/10970413f3a8de7c36a7d8ce459bbfdf3d179b19), without contradicting its restriction. It also avoids the obstruction to simply copying the same optimal rank-eight alignment to three slices: the three nonzero last-pair values need not have the same table.

## Archive and validation

The [November adjacent-port seam](https://github.com/eliottcassidy2000/math/commit/5c98f5d4fae6c803b6d4cd1554383931131c9492) distinguishes keeping the actual port from knowing only that it was activated. Here keeping one two-bit label is sufficient to move both unrestricted upper bounds. I reread the Hamming eigenmatrix calculation via the [primary association-scheme source's generating-function step](https://link.springer.com/article/10.1007/s00373-026-03063-3), which comes from multiplying single-coordinate character sums. The marked factor here is the full four-entry Walsh row, not that Hamming merge. This is a weighted frequency construction, not an identification with ordinary tournament edit distance.

```js
const cases=[{"sizes":[2,2],"odd":0,"cost":103,"W":[117,0,0,4,2,1,3,3,59,102,106,14,2,19,1,15,3,0,0,2,0,1,19,17,11,10,6,6,0,3,1,13,1,0,0,0]},{"sizes":[3,1],"odd":1,"cost":82,"W":[2,247,97,67,59,10,6,6,21,2,14,0,42,1,23,23,0,5,3,5,1,0,0,0,3,0,0,18,0,7,1,1]}];
for(const {sizes:[a,b],odd,cost,W} of cases){
 const N=1<<10,values=new Int32Array(N);let outside=0,inside=0;
 for(let x=0;x<N;x++){
  const y=Array.from({length:5},(_,j)=>(x>>(2*j))&3);
  const i=y.slice(0,a).filter(Boolean).length,j=y.slice(a,a+b).filter(Boolean).length,c=y[4];
  const h=(i+j+Number(c!==0))%2===odd?1:0;
  const w=W[4*(i*(b+1)+j)+c];if((w&1)!==h)throw Error('parity');
  values[x]=w;outside+=Number(!h&&w!==0);inside+=h;
 }
 if(outside!==cost||inside!==(odd?528:496))throw Error('size');
 for(let t=1;t<N;t*=2)for(let x=0;x<N;x+=2*t)for(let j=0;j<t;j++){
   const a=values[x+j],b=values[x+j+t];values[x+j]=a+b;values[x+j+t]=a-b;
 }
 if(values.some(x=>x%256))throw Error('Walsh');
 console.log({inside,outside,distinctWalshValues:new Set(values).size});
}
```
