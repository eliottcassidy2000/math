# Order-four relabeling forces twelve rows outside complete Fano orbits

For any balanced 39-row bank B realizing the [forced Fano transport](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md), and any order-four Fano element g, at least **twelve** rows belong to incomplete g-orbits. Hence **|B △ gB|≥8**, improving the earlier [order-four bound of six](https://github.com/eliottcassidy2000/math/blob/36e10545fb362cc8c840284c49346b23cd5c66ea/research/septenary39-cyclotomic-orbit-defect-and-marked-distance.md). This gives no existence claim or sharpness claim.

Every order-four element of GL(3,2) is conjugate to the matrix with basis images (1,3,6): in characteristic two its nilpotent part has a single size-three Jordan block. Its action on the 5,040 candidate permutations has eight singleton orbits, twenty size-two orbits, and 1,248 size-four orbits. A complete orbit in B cannot overshoot any prescribed cell. Of all these candidate orbits exactly 232 meet that condition; their union misses the 36 unit-demand cells listed in the certificate. Assign these cells weights in {1,2,3} as below. Their total demand is 72, while an arbitrary individual permutation covers at most six units. Every selected row contributing to these weights must belong to an incomplete orbit, so at least 12 rows belong to such orbits.

A proper subset of a size-four orbit has at most three rows and at least one exit under g; a proper subset of a size-two orbit has one row and one exit. Thus at least four exits are needed, giving symmetric difference at least eight. This argument uses a weighted positive packing certificate on cells, not a randomized hash or a search for a complete bank.

## Integer replay

Use V,T,desired,perms,cells from the [sevenfold replay](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md) before its orbit enumeration. Number the 1,225 triple cells from zero in its lexicographic convention.

```js
const f4=V.map(x=>(x&1?1:0)^(x&2?3:0)^(x&4?6:0));
const i4=V.map(x=>f4.indexOf(x)+1);
const t4=V.map(x=>V.find(y=>V.every(z=>dot(y,f4[z-1])===dot(x,z))));
const move4=p=>i4.map(x=>t4[p[x-1]-1]);
const seen4=new Set(),covered4=new Uint8Array(1225),hist4={};let allowed4=0;
for(const p of perms)if(!seen4.has(p.join())){
 let a=p,count=0,R=new Uint8Array(1225);
 do{seen4.add(a.join());count++;for(const k of cells(a))R[k]++;a=move4(a);}while(a.join()!==p.join());
 hist4[count]=(hist4[count]??0)+1;
 if(R.some((x,i)=>x>desired[i]))continue;
 allowed4++;for(let i=0;i<1225;i++)if(R[i])covered4[i]=1;
}
const I=[2,5,9,11,12,18,25,27,30,32,317,327,333,335,345,370,405,440,475,492,502,508,510,520,674,685,692,849,860,867,884,895,902,1059,1070,1077];
const W=[3,3,2,3,3,3,3,2,3,3,1,1,1,2,1,3,3,3,3,1,1,1,2,1,1,3,1,1,3,1,1,3,1,1,3,1];
const w4=new Uint8Array(1225);I.forEach((k,j)=>w4[k]=W[j]);
if(JSON.stringify(hist4)!=='{"1":8,"2":20,"4":1248}'||allowed4!==232||
 I.some(k=>covered4[k]||desired[k]!==1)||W.reduce((s,v)=>s+v,0)!==72||
 perms.some(p=>cells(p).reduce((s,k)=>s+w4[k],0)>6))throw Error("order-four certificate");
```
