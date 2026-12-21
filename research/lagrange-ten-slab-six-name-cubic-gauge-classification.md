# Six-name cubic gauges split into a 2-factor and a pentagon

At half-weight five, [Erdős constructed a cubic gauge on six names](https://github.com/eliottcassidy2000/math/blob/e02f76074d7de795d312e0501ab1bde0b4c5c4c5/research/erdos-ten-coordinate-cubic-boolean-gauge.md), attaining [Shannon's six-name lower bound](https://github.com/eliottcassidy2000/math/blob/c05a3b3194ccd922dbebf444bae094e07a29750e/research/shannon-prime-power-halfweight-boolean-gauge-junta-obstruction.md). Compare the [earlier marked polyhedral dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-fcc-bcc-metagraph-leaf-symmetry.md). Here is the full classification on a specified six-name support. It does not enumerate the gauges with more than six essential names.

Normalize the global sign so the auxiliary six-cube polynomial has F(++++++)>0. Every solution is obtained by two **independent** choices:
- A 2-regular simple graph G on the six names. At weight four, F=+1 just when the two absent names form an edge of G.
- Choose a named member 0 and an undirected pentagon H on the other five. At weight three, F=+1 on a triple through 0 just when its other two names are adjacent in H. Complementary triples have opposite signs.

At weight five F is always +1, and the remaining feasible layers follow by oddness. The two infeasible values are ±5. There are 70 choices of G (60 hexagons and 10 pairs of triangles), and 12 pentagons H. Thus there are **840 projective gauges on each specified support**, or **176,400 over all six-subsets of ten**, with no double counting by the support floor. Under coordinate permutations the 840 choices have precisely four orbits: sizes 30,20,10,10, with stabilizers respectively C2,C3,S3,S3. The first three use a hexagon for G and the last uses two triangles. The four ordinary stabilizer towers therefore separate into the C2 and C3 collapses and two already-complete S3 examples.

## Why these readings are forced

Average any cubic representative over complement with a minus sign to make it odd on the full six-cube; it then has only Walsh degrees 1 and 3. The values on the 62 feasible sign patterns uniquely fix an odd cubic: any difference supported just on the two constant patterns has a nonzero degree-five coefficient unless it vanishes. Write a=F(++++++). A degree-five coefficient also shows a is an integer: the two pole contributions total 2a, while the other 62 signs sum to an even integer with Walsh signs included.

Let U be the sum of F on the six weight-five patterns and V its sum on the fifteen weight-four patterns. The multiplicities from extending to the ten-name slice at weights 1..5 are 1,4,6,4,1. Orthogonality to the sum of the six coordinates gives U=−2V. Thus V is one of ±1,±3. The symmetrized cubic is odd in the six-coordinate sum s and has values U/6 at s=4 and V/15 at s=2. Interpolating the odd cubic there gives a=−5V/3 at s=6. Integrality and normalization force a=5,V=−3,U=6.

For each named coordinate i, let U_i,V_i,W_i denote sums of F times x_i on the weight-five, weight-four, and weight-three layers. Since U_i=4, the slice orthogonality and the degree-five Walsh coefficient missing i give
```
8 + 8V_i + 6W_i = 0,
10 − 8 + 2V_i − W_i = 0.
```
Hence V_i=−1 and W_i=0 independently. At weight four V_i=7−4deg_G(i), so G is 2-regular. At weight three, oddness chooses one positive triple in each complementary pair. W_i=0 says each name lies in five positive triples. The five positive triples through 0 define edges of H. For a different name i the total positive incidence is 1+2deg_H(i): its incidence through 0 is deg_H(i), and the complements of the inactive edges not meeting i contribute 1+deg_H(i). Thus H is 2-regular on five names, so a pentagon. Conversely these assignments make all six degree-five coefficients and all six slice coordinate pairings vanish. Oddness then gives degree ≤3 on the cube, and the equal treatment of the four unused coordinates gives orthogonality to them as well, since their sum is minus the marked sum on the balanced slice. Thus the resulting unit signs are exactly the cubic gauges.

## Orbit replay for the four stabilizers

Fix one H since permutations fixing 0 act transitively on pentagons. On all six names the stabilizer of its full middle-layer sign set has size 60. The following checks its orbits on the 2-factors and the group order profiles. Stabilizers of order six with three elements of order two are S3.
```js
const ps=[];
function go(p){if(p.length===6){ps.push(p);return}
 for(let i=0;i<6;i++)if(!p.includes(i))go([...p,i]);}
go([]);
const bm=(p,x)=>p.reduce((z,j,i)=>z|(((x>>i)&1)<<j),0);
const pos=new Set;
for(let i=1;i<=5;i++)for(let j=i+1;j<=5;j++){
 let x=1+(1<<i)+(1<<j);
 pos.add(j-i===1||(i===1&&j===5)?x:63^x);
}
const H=ps.filter(p=>[...pos].every(x=>pos.has(bm(p,x))));
if(H.length!==60)throw Error("middle stabilizer");
const es=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)es.push((1<<i)|(1<<j));
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n;};
const act=(p,g)=>es.reduce((z,e,i)=>g>>i&1?z|(1<<es.indexOf(bm(p,e))):z,0);
const ord=p=>{let q=p,n=1;while(q.some((x,i)=>x!==i)){q=q.map(j=>p[j]);n++}return n;};
const seen=new Set,out=[];
for(let g=0;g<1<<15;g++){
 if(pc(g)!==6||seen.has(g))continue;
 const e=es.filter((_,i)=>g>>i&1);
 if(Array.from({length:6},(_,i)=>e.filter(x=>x>>i&1).length).some(d=>d!==2))continue;
 const orb=new Set(H.map(p=>act(p,g)));for(const x of orb)seen.add(x);
 let tri=false;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
   if([i,j,k].every((a,t)=>e.includes((1<<a)|(1<<[i,j,k][(t+1)%3]))))tri=true;
 out.push([orb.size,tri,H.filter(p=>act(p,g)===g).map(ord).sort().join("")].join(":"));
}
if(seen.size!==70||out.sort().join()!=="10:false:122233,10:true:122233,20:false:133,30:false:12")
 throw Error(out.join());
```
The local pentagon here belongs to the feasible middle layer; it is not a choice of one of the six hidden coordinate gauges. The point of the factorization is that it separates the two independent choices even though both can be detected in one ten-name sign word.
