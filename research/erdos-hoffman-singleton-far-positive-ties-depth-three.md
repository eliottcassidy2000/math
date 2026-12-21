# Hoffman–Singleton far endpoint: 29 positive ties at depth three

[Littlewood's Petersen tree](https://github.com/eliottcassidy2000/math/blob/b34814ee4602093da56c87e344fd3bb4eca7b263/research/littlewood-petersen-depth-two-far-tie-tree.md) shows that cheap projected relations can close without a cycle of original labels. [The weighted tree criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/9bc1816df31f0486711135fb3b7d907066260263/concepts/proof-extraction/projected-tree-positive-tie-circuit.md) explains the flow version. At degree seven switch the primitive object: use [Kaczynski's shortest +2 endpoint vectors](https://github.com/eliottcassidy2000/math/blob/2d632c5f6cd1a4ed1af1d5df5e411ef1b4036b35/research/hoffman-singleton-minimum-affine-kernel-heawood-pentagons.md), differences of anticomplete pentagons, not differences of pointed projector columns. This drops the mass from 8 to 5, so there is padding at denominator 8 rather than 16. The key extra test beyond a basis is a full-support linear dependence.

## Explicit certificate

Use vertices 5i+j and 25+5i+j for i,j in Z/5. Within the first kind's i-block join j to j±1; within the second kind's i-block join j to j±2. Across kinds join (i,j) to (k,j+ik). For each pair below, z_i is the signed vector of its first pentagon minus its second. The first 28 vectors are independent modulo 1009, and the following integer weights satisfy sum W_i z_i = 2 z_29 exactly. Every W_i is nonzero, so orient the first 28 vectors by sign(W_i) and reverse z_29. These 29 vectors have a strictly positive dependence with weights |W_i| and 2. Each has positive and negative mass 5.

## Why this proves the depth/count tradeoff

Apply [Euler's common-displacement ties](https://github.com/eliottcassidy2000/math/blob/2053f931a65c4de90715824129453cb34ddc83cc/research/euler-moore-cyclic-optimal-ties-shallow.md) with H=8 and three padding shares. Fix distinct labels a,b. For an oriented vector z, put X=(z^-+3e_b)/8, Y=(z^++3e_b)/8, P=X+(e_a−e_b)/8. The three lists are legal and each has a distinct participating representative: X and P get distinct labels from the five negative labels, Y gets one from the five positive labels. The tie has positive distance in the intended real chart since X=Y there and P−X=(e_a−e_b)/8. In any candidate chart expand ||X−P||²=||Y−P||² and sum with the strictly positive weights. The common displacement kills the linear terms; the sum of squared discrepancies can vanish only if each relation is imposed. Rank 28 gives the full far-side kernel.

Thus 29 is [the sharp positive-tie count for this affine-rank certificate](https://github.com/eliottcassidy2000/math/blob/72812cda8386b9c90fc09b0164628e09e69e5e8c/research/space-from-reason-exact-affine-rank-ceiling-tie-budget.md), realized at depth three. Depth three is also sharp in the relation-list recipe: the minimum nonzero mass is 5, while depth two exposes at most four shares. This is not a lower bound for arbitrary positive comparisons that do not encode coincident relation endpoints. Neither the degree-57 far-side optimal depth-six count nor the degree-57 graph existence question is settled.

## Exact replay

```js
const pairs=[[[11,12,22,27,35],[14,15,16,40,47]],[[7,8,15,33,47],[17,18,20,38,42]],[[9,24,29,30,33],[10,18,25,28,39]],[[15,24,33,45,47],[17,22,27,35,38]],[[5,9,18,31,42],[15,16,21,26,47]],[[0,1,4,36,39],[5,6,19,32,43]],[[0,1,19,35,46],[12,16,17,27,34]],[[25,26,27,28,29],[30,31,32,33,34]],[[8,9,17,30,41],[14,22,23,31,40]],[[0,3,4,25,28],[6,7,19,32,46]],[[11,15,33,42,44],[14,17,27,29,38]],[[9,22,27,29,48],[13,18,28,37,39]],[[14,23,36,38,40],[18,19,45,46,48]],[[5,23,40,43,49],[10,18,39,45,48]],[[3,23,24,28,33],[5,6,9,42,44]],[[2,13,14,37,47],[6,7,11,26,33]],[[0,20,24,25,45],[7,8,9,36,39]],[[3,8,9,28,48],[11,12,17,27,49]],[[6,24,26,29,45],[10,15,25,36,39]],[[11,12,13,42,44],[19,23,24,29,32]],[[3,18,19,28,43],[16,20,24,34,37]],[[6,7,10,32,39],[9,20,24,29,42]],[[3,12,36,38,43],[7,8,46,47,49]],[[12,19,32,34,43],[14,17,38,47,49]],[[0,23,25,28,40],[6,17,38,41,44]],[[0,5,25,35,37],[3,7,33,46,48]],[[2,3,22,27,48],[15,18,19,36,39]],[[0,1,6,26,45],[10,13,14,37,39]],[[5,21,43,47,49],[10,16,32,34,48]]];
const W=[2,4,-4,1,-2,5,-2,-3,1,-5,-1,-3,-1,3,-5,-3,3,1,1,-3,4,-5,3,-3,1,1,3,-3];
const V=Array.from({length:50},(_,i)=>i);
const mod5=x=>(x%5+5)%5;
function adj(x,y){
 const a=Math.floor(x/5), b=Math.floor(y/5),j=x%5,l=y%5;
 if(a<5&&b<5)return a===b&&[1,4].includes(mod5(j-l));
 if(a>=5&&b>=5)return a===b&&[2,3].includes(mod5(j-l));
 if(a>=5)return adj(y,x);
 return mod5(a*(b-5)+j)===l;
}
const N=V.map(x=>V.filter(y=>adj(x,y)));
const cols=pairs.map(([p,q])=>{
 if(p.length!==5||q.length!==5||new Set([...p,...q]).size!==10)throw Error("lists");
 return V.map(x=>+p.includes(x)-q.includes(x));
});
for(const z of cols)for(const i of V)
 if(N[i].reduce((s,j)=>s+z[j],0)!==2*z[i])throw Error("eigen");
if(W.some(w=>!w))throw Error("weight zero");
for(const i of V)if(W.reduce((s,w,j)=>s+w*cols[j][i],0)!==2*cols[28][i])throw Error("dependence");
const mod=x=>(x%1009+1009)%1009, R=V.map(i=>cols.slice(0,28).map(z=>mod(z[i])));
for(let c=0;c<28;c++){
 const a=R.findIndex((r,i)=>i>=c&&r[c]); if(a<0)throw Error("rank");
 [R[c],R[a]]=[R[a],R[c]];
 for(let i=c+1;i<50;i++){
  const x=R[c][c],y=R[i][c];
  R[i]=R[i].map((z,j)=>mod(x*z-y*R[c][j]));
 }
}
console.log("29 nonzero relations, full support, rank 28");
```
