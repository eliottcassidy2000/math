# Which of the first 25 hexagonal Farey norms have square-sum neighbors?

The [quartic square-sum criterion](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) scans by the sum of both norms. Hold one norm fixed instead, letting the other grow without a cutoff. Of the six primitive hexagonal norms through 25, **1 has one neighbor; 3, 7 and 19 have infinitely many; 13 and 21 have none**. The first neighbor of 19 is already 81,777, well outside the first-25 table.

| Anchor A | First neighboring norm | Smallest square-root of the total | Classification |
|---:|---:|---:|---|
| 1 | 3 | 2 | Unique |
| 3 | 1 | 2 | Infinitely many, two full Pell families |
| 7 | 93 | 10 | Infinitely many, two families restricted to odd powers |
| 13 | none | none | Ruled out modulo 7² |
| 19 | 81777 | 286 | Infinitely many, two families restricted to odd powers |
| 21 | none | none | Ruled out modulo 19² |

## Marked inverse problem

Take a primitive ray u of norm A. Fix a determinant-one partner v₀ and let S₀ be the doubled hexagonal inner product of u with v₀. Every determinant-one partner is v₀+tu for integer t. Thus its doubled inner product S is exactly S₀ modulo 2A; reversing the determinant changes the sign class. For the six anchors the primitive representatives are unique up to the dihedral symmetries, as in the [first-25 norm atlas](https://github.com/eliottcassidy2000/math/blob/97bdb03e3aab2819192d8379677b293619669bc3/research/first-25-farey-reflection-and-square-sum-seams.md). The respective cross marks S₀ are 1,3,9,19,15,33, using partner (0,1) for (1,0) and determinant-one completions for the remaining representatives.

Since 4AB−S²=3, a sum A+B=k² is exactly
```
S² − A Y² = −(4A²+3),       Y=2k>0,
Y≡0 mod 4,                  S≡±S₀ mod 2A.
```
The first pin uses the earlier quartic parity obstruction to odd k. Conversely the second pin gives a literal partner on the original ray, with B=(S²+3)/(4A); it is not just an unmarked Pell solution. For A=1, the factors Y−S and Y+S multiply to 7, which gives only Y=4. For A=13, 4A²+3=7·97 and 13 is a nonsquare modulo 7. Thus modulo 7 both S,Y would vanish, contradicting the valuation-one norm modulo 49. For A=21, 4A²+3=3·19·31 and 21≡2 is a nonsquare modulo 19; the same argument modulo 361 excludes it.

## The remaining orbits are finite to start and infinite to extend

For A=3,7,19 take norm-one units epsilon=7+4√3, 8+3√7, 170+39√19, respectively. No claim about a fundamental unit is needed. Write Q=4A²+3 and alpha=S+Y√A>0. Reduce by powers of epsilon to the half-open interval [√(Q/epsilon),√(Q epsilon)). Since Y=(alpha+Q/alpha)/(2√A), a reduced representative has
```
Y² ≤ Q (u₀+1)/(2A),    u₀=real coefficient of epsilon.
```
This limits Y to 7,11,80 respectively. Checking the norm leaves the signed seeds shown below; the displayed signs all lie in the chosen interval. In each case the marked pins repeat in the finite ring modulo 4A and give the stated phases.

| A | Reduced (S,Y) | Allowed powers j from the seed |
|---:|---|---|
| 3 | (±3,4), (±6,5) | Every j on (±3,4), none on (±6,5) |
| 7 | (±12,7) | Odd j on either seed |
| 19 | (±42,13) | Odd j on either seed |

To count nonnegative S once, retain powers after alpha≥√Q; the positive branch then has strictly increasing Y. At 19, multiplying the negative seed by epsilon gives (2493,572), with k=286. At 7 the negative seed gives (51,20). These are the smaller accepted representatives versus the positive seeds. The distinct neighboring norms up to a cap H grow as (log H)/log epsilon+O(1) for A=3 and (log H)/(2 log epsilon)+O(1) for A=7,19. These are asymptotics for the fixed ray, not the number of quartic survivors across all rays.

This combines the [marked square-sum endpoint principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md), [separate squareclasses before comparing integer heights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md), and [hexagonal versus square geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md). The important mark is the cross entry S mod 2A. The two excluded anchors are local failures, unlike a Pell equation that passes every local square test but fails globally.

```js
const fixtures=[
 [3,3,7,4,7,[[3,4],[-3,4],[6,5],[-6,5]],2,1],
 [7,9,8,3,11,[[12,7],[-12,7]],10,93],
 [19,15,170,39,80,[[42,13],[-42,13]],286,81777]
];
for(const [A,s,u,v,N,seeds,k0,B0] of fixtures){
 const Q=4*A*A+3;
 if(u*u-A*v*v!==1||2*A*N*N>Q*(u+1)||2*A*(N+1)**2<=Q*(u+1))throw Error("bound");
 const got=[];
 for(let y=1;y<=N;y++)if(A*y*y>=Q){
  const x=Math.floor(Math.sqrt(A*y*y-Q));
  if(x*x===A*y*y-Q)got.push([x,y],[-x,y]);
 }
 if(JSON.stringify(got)!==JSON.stringify(seeds))throw Error("seeds");
 const M=4*A, mod=(x,d=M)=>(x%d+d)%d;
 let best=Infinity;
 for(const [x0,y0] of seeds){
  let x=mod(x0),y=mod(y0),j=0;
  do{
   const good=y%4===0&&(mod(x-s,2*A)===0||mod(x+s,2*A)===0);
   if(good!==(A===3?y0===4:j%2===1))throw Error("phase");
   [x,y]=[mod(u*x+A*v*y),mod(v*x+u*y)]; j++;
   if(j>10000)throw Error("period");
  }while(x!==mod(x0)||y!==mod(y0));
  let X=x0,Y=y0;
  for(let t=0;t<2;t++){
   if(X>=0&&Y%4===0&&(mod(X-s,2*A)===0||mod(X+s,2*A)===0))best=Math.min(best,Y/2);
   [X,Y]=[u*X+A*v*Y,v*X+u*Y];
  }
 }
 if(best!==k0||best*best-A!==B0)throw Error("first");
}
```
