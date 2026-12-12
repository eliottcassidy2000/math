# The fifth-way obstruction has a rigid weak-bias phase and an exact rational price

2026-12-12. Companion to [Hadamard's exact strong-bias optimum](https://github.com/eliottcassidy2000/math/commit/add3f4c115b7c738fe2ccab1750385d4089cc055) for Riemann's masks (2,8,20,38,42). The strong fractional phase is not the weak phase.

Fix threshold a>sqrt(2) and common bias b, put D=b²/(1−b²). For all sufficiently small b>0, the exact price of the frustrated five carriers equals

    [a²/(2(1−b²))] (5+8D/9)/(1+29D/9+40D²/81) − 5.

In the compatible five-carrier bank the analogous price is [a²/(2(1−b²))]·5/(1+29D/9)−5. The two prices are therefore separated also in the weak regime (by a positive leading term (4a²/9)b²), while every proper subbank retains the same price as its compatible analogue. In the weak regime for the frustrated bank **all** optimizing relative phases are on the grid, precisely the eight points in the replay. A unique grid phase is not predicted: all eight have the same active Gram up to permutation.

Proof. The first weak-bias objective from the [maximum face theorem](https://github.com/eliottcassidy2000/math/commit/74ca466ffcceccae47101258507603f329008e32) is minimizing total distance. On the grid its minimum 22 is attained at eight points, with one distance 4 and all other distances 2. No two fit into a common legal simplex: with the first carrier fixed, each simplex's vertices form a coordinatewise increasing chain with increments in {0,1} modulo 18. Thus every true weak optimum is at a grid point from the list, and the price does not depend on which one. The compatible Gram with all off-diagonals 5/9 entrywise dominates every possible alignment, and the dual uses nonnegative coefficients, so that aligned Gram is an optimum.

In the small b regime all soft penalties are in the positive quadratic branch at the fixed Gram optimum. The residual completion-of-square formula is equivalently a²/[2(1−b²)] times 1^T(I+DG)^−1 1, minus 5. The frustrated Gram acts on vectors constant within the two endpoints of the defective edge and the remaining three through the quotient matrix ((10,15),(10,19))/9. The solution to (I+DG)u=1 therefore has group values ((1+4D/9),1) divided by det(I+DG on groups)=1+29D/9+40D²/81. The compatible case is the uniform row sum 29/9. The two prices have the asserted expansion. For the proper subbanks, Riemann's exact simultaneous attainability and the same nonnegative dual give identical minima, not merely matching Taylor terms.

```js
const orbit=x=>Array.from({length:18},()=>{const z=x;x=((x<<1)&511)|((x>>8)^1);return z});
const O=[8,20,38,42].map(orbit), pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const hits=[];
for(let a=0;a<18;a++)for(let b=0;b<18;b++)for(let c=0;c<18;c++)for(let d=0;d<18;d++){
 const w=[2,O[0][a],O[1][b],O[2][c],O[3][d]],ds=[];
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)ds.push(pop(w[i]^w[j]));
 const s=ds.reduce((u,v)=>u+v,0);
 if(s<22)throw Error('lower sum');
 if(s===22){
  if(ds.filter(x=>x===2).length!==9 || ds.filter(x=>x===4).length!==1)throw Error('profile');
  hits.push([a,b,c,d]);
 }
}
const expected=[[0,17,14,0],[2,3,0,14],[2,17,14,0],[16,15,14,14],
 [16,17,14,0],[16,17,14,10],[16,17,14,14],[16,17,14,16]];
if(JSON.stringify(hits)!==JSON.stringify(expected))throw Error('hits');
for(let i=0;i<hits.length;i++)for(let j=0;j<i;j++){
 const d=hits[i].map((x,k)=>(x-hits[j][k]+18)%18);
 if(d.every(x=>x<=1)||d.every(x=>x===0||x===17))throw Error('shared simplex');
}
```

This gives two exact regimes and a real change of physical phase. It does not determine the crossover, nor any arithmetic-global theorem.
