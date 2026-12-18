# Balanced anchored seven-symbol rainbow menus: 38 to 49 coordinates

For two fixed shores of size seven, choose perfect matchings crossing that common cut. Equivalently choose permutations of seven points so that for every A,B of the same size at most three, some permutation sends A onto B. Sizes four and higher follow by complements. The [affine obstruction](https://github.com/eliottcassidy2000/math/blob/38537cc17a44fc873c88719cbadee582173ebfdc/research/quinary-rainbow-affine-ten-classification.md) shows that the unmodified affine family does not suffice. Here the balanced anchored optimum is between **38 and 49**. The lower bound allows all permutations (and repeats), and the upper is seven explicit permutations followed by the seven target translations.

## Why 37 are impossible

Pad a smaller family by repeats to get exactly 37. Let c_xy count the permutations sending x to y. Sum the triple-cover demand over the 15 source triples containing x and the 15 target triples containing y. A permutation contributes 15 if it sends x to y and five otherwise, by including the preimage of y in the source triple. Thus 185+10c_xy ≥225 and c_xy≥4.

Fix a source pair S. Its 37 images form a multigraph with degree d_i=Σ_{x∈S}c_xi at target i and edge multiplicities n_ij. Sum the triple-cover demand over the five source triples containing S and the five target triples containing {i,j}. Images equal to {i,j} contribute five, images meeting it in one point contribute one, other images contribute zero. Thus
```
3 n_ij + d_i+d_j ≥ 25.
```
The sum of the degrees is 74 and each is at least eight. The seven short integer inequalities
```
d_i ≥ Σ_{j≠i} max(0, ceil((25−d_i−d_j)/3))
```
leave only the sorted profile (10,10,10,10,10,12,12), as checked by the finite 248-profile replay below. An actual cover must have that profile for every source pair.

In each fixed target column the seven counts c_xy therefore have all pair sums 10 or 12, so they have the same parity. If even, there is at most one 4 and all others are at least 6, so their sum exceeds 37. If odd, the column must consist of six 5s and one 7. The row sums force the 7s to form a permutation matrix, which may be made diagonal by relabeling.

Now fix a source triple A. Each target triple must occur once among its 37 images, leaving exactly two extra images. Their vertex degrees are two at vertices in A and zero elsewhere: the counts per target vertex are 17 in A and 15 elsewhere. Hence both extra triples equal A. Go back to the pair test but take target pair equal to the source pair S. Each of the five source triples containing S now contributes two extra incidences, so the exact count in that pair test is 35. However d_i+d_j=24 for {i,j}=S under the diagonal normalization. Therefore 3n_ij+24=35, impossible.

## Exact upper witness and replay

The following seven base permutations and their seven target translations cover every requested set transport. This verifies all 1,716 ordered pairs of equal-size subsets of sizes 0 through 3, not just each affine orbit separately.

```js
const W=[[0,3,5,6,1,4,2],[0,2,1,3,5,6,4],[0,3,5,1,4,2,6],[0,6,3,4,5,1,2],[0,2,3,6,5,4,1],[0,6,3,5,4,2,1],[0,2,6,5,1,4,3]];
const S=Array.from({length:128},(_,x)=>x);
const pop=x=>x.toString(2).split("1").length-1;
let covered=0;
for(const A of S.filter(x=>pop(x)<=3)){
 const images=new Set();
 for(const w of W)for(let b=0;b<7;b++){
  let v=0;for(let x=0;x<7;x++)if(A>>x&1)v|=1<<((w[x]+b)%7);
  images.add(v);
 }
 if(images.size!==[1,7,21,35][pop(A)])throw Error("uncovered "+A);
 covered+=images.size;
}
const ok=[];
function degree(v,left){
 if(v.length===7){
  if(left)return;
  if(v.every((x,i)=>x>=v.reduce((s,y,j)=>s+(i===j?0:Math.max(0,Math.ceil((25-x-y)/3))),0)))ok.push(v);
  return;
 }
 for(let x=v.at(-1)??8;x<=Math.floor(left/(7-v.length));x++)degree([...v,x],left-x);
}
degree([],74);
if(JSON.stringify(ok)!=="[[10,10,10,10,10,12,12]]"||covered!==1716)
 throw Error("check totals "+covered);

```

The [anchored small-width model](https://github.com/eliottcassidy2000/math/blob/2a8018e18c1f6037294d81ac1bff94d0de5d9805/research/cauchy-rainbow-menu-anchored-widths-three-four-five.md) supplies the matching dictionary. The argument does not give a lower bound when nonmatching coordinate partitions are allowed, with or without a common anchor, or a prime-phase realization.
