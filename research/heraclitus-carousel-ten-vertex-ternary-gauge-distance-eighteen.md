# The ten-vertex carousel's ternary class has arc distance 18

On the 9-carousel add vertex 9 with outgoing neighbors {0,3,6}; fill every directed triangle. The [carousel loop calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/76c311e2a3ea062ea21c2fd4866641fde66dd818/research/carousel-cyclic-face-loop-group-and-sharp-three-torsion.md) gives C3. The [13-disjoint-read construction](https://github.com/eliottcassidy2000/math/blob/67a1a9ae0af8be13ba75f85cc1864ee60d15a32d/research/carousel-ten-vertex-order-three-thirteen-arc-disjoint-reads.md) can correct six erroneous readouts of separately measured triangles. If the physical inputs are the **individual oriented arc labels**, a different exact metric applies: the order-three class can be recovered after eight wrong arc labels, or seventeen erased labels.

A marked ternary arc tape is a 1-cochain on the oriented complete graph. An honest tape sums to zero on every directed triangular face. Potential changes contribute `g(target)−g(source)` and do not change the class. Let v take value 2 on each old arc, 1 out of the apex, and 0 into the apex. It is a cocycle: old triangles sum to 6, and apex triangles sum to 3. It is not a cut because its transitive (0,1,2) comparison is nonzero. Thus the three honest classes are v times 0,1,2 plus the full potential-difference space. On a connected graph fixing g(0)=0 lists every frame change once.

The exact minimum Hamming support of v+dg is **18**. There are nine potential lists attaining it; one is g=(0,1,1,1,2,2,2,0,0,0). Negating a tape preserves its support, so the minimum for 2v is also 18. The exhaustive check below tests all 19,683 frames using exact residues:
```js
const O=new Set([0,3,6]), E=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 const forward=j===9 ? !O.has(i) : j-i<=4;
 const [s,t]=forward?[i,j]:[j,i];
 E.push([s,t,s===9?1:t===9?0:2]);
}
let best=45,multiplicity=0;
for(let w=0;w<3**9;w++){
 let x=w, g=[0];
 for(let i=1;i<10;i++){g.push(x%3);x=Math.floor(x/3);}
 const cost=E.filter(([s,t,c])=>(c+g[t]-g[s]+3)%3!==0).length;
 if(cost<best){best=cost;multiplicity=0;}
 if(cost===best)multiplicity++;
}
if(best!==18||multiplicity!==9)throw Error([best,multiplicity]);
```
Nearest-class decoding by minimizing disagreement with the three affine spaces succeeds uniformly with e wrong arcs and s erasures iff 2e+s<18. For sufficiency triangle inequality separates the classes on the unerased coordinates. For sharpness take two minimum-distance words, erase up to s of their differing coordinates, and on the remaining differing coordinates take a received tape agreeing partly with each, with at most e disagreements to either. This is the exact worst-case hardware arc-error budget. It does not improve the number of arbitrary corruptions that a separately supplied bank of thirteen whole-triangle reports can tolerate. It also does not assert a real additive pressure character sees the torsion.
