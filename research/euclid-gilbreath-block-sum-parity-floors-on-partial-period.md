# Incomplete-period parity floors with aligned block sums

Combine [Lagrange's aligned-sum constraint](https://github.com/eliottcassidy2000/math/blob/d7ade0cb17ebd8780b38d64bd57e77e6e499157d/research/lagrange-gilbreath-aligned-block-sum-parity-kernel.md) with the [partial-period weighting](https://github.com/eliottcassidy2000/math/blob/bb183f1c7f83425baed760f393054902f6d372b3/research/euclid-gilbreath-weighted-parity-kernel-minimum-and-multiplicity.md). Take 262144+R raw sites, 0≤R≤128, and observe the sums of all complete aligned blocks of width B (the final incomplete block, if any, is not measured). Require the entire row-110 parity word to remain fixed. The parity-only minimum number of sites that can change is as follows. Each listed R is the first point of the indicated new floor.

| Block width | Floor at R=0 | First +1 | First +2 | First +3 | First +4 |
|---:|---:|---:|---:|---:|---:|
| 2 | 8192 | 95 | 96 | 127 | 128 |
| 4, 8, 16, 32 | 8192 | 110 | 112 | 127 | 128 |
| 64, 128 | 4096 | 96 | 128 | — | — |

For example with eight-site sums the 110th extra site is the first to raise the floor, and there are six minimal masks then. At R=112 the increase is already two, with 264 minimum masks. This differs from both the unconstrained incomplete-period case and the model where all bits in a block flip together.

## Why a small census is exact

Each admissible alias repeats its 128-site phase, and Lagrange's dual checks plus the block-parity rows completely characterize the phase. All phase positions have weight at least 2048; exactly the first R have weight 2049. The minimum therefore always comes from a phase whose **unweighted** size is minimal: adding even one phase position would cost more than all the partial-period surcharges on a size-four support. For the width-2 through width-32 models, enumerate only the weight-four supports by matching pair syndromes; for widths 64 or 128 enumerate only syndrome-zero pairs. Then the weighted correction is exactly the minimum of |support∩[0,R)| over this finite support list. Recording minimizers gives multiplicities without testing any larger supports.

```js
const column=Array.from({length:128},(_,i)=>{
 let v=0n;for(let j=0;j<18;j++)if((i&j)===j)v|=1n<<BigInt(j);return v;
});
for(const B of [2,4,8,16,32,64,128]){
 const lists=new Map(),pairs=[],quads=new Set();
 for(let i=0;i<128;i++)for(let j=i+1;j<128;j++){
  const z=column[i]^column[j]^(1n<<BigInt(18+(i/B|0)))^(1n<<BigInt(18+(j/B|0)));
  if(!z)pairs.push([i,j]);
  if(!lists.has(z))lists.set(z,[]);lists.get(z).push([i,j]);
 }
 if(!pairs.length)for(const A of lists.values())
  for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
   const s=A[i].concat(A[j]);if(new Set(s).size===4)quads.add(s.sort((a,b)=>a-b).join(","));
  }
 const supports=pairs.length?pairs:[...quads].map(z=>z.split(",").map(Number));
 let prev=-1,cliffs=[];
 for(let R=0;R<=128;R++){
  let min=Infinity,count=0;
  for(const s of supports){
   const z=s.filter(i=>i<R).length;
   if(z<min){min=z;count=0;}if(z===min)count++;
  }
  if(min!==prev){cliffs.push([R,min,count]);prev=min;}
 }
 console.log(B,cliffs);
}
```

This calculation fixes only parity of sums and the seed. Equality of the actual integer sums, the integer seed, and prime adjacency remain additional tests. The model deliberately leaves a possible last partial block unmeasured.
