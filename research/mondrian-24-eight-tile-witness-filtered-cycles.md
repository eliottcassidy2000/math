# The eight-tile Mondrian obstruction is a cycle in each of four filtered graphs

This explains [Cayley's tiles 6–13 certificate](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md). Use the rival's unique mod-1024 valuation word and the fixed named contact diagrams from that note. The support is not a single ordinary loop on the entire graph. It is a cycle separately in each relevant *valuation quotient*, and the residual bit reduces to a quadratic in just three effective binary coordinates. This gives a verification with seven scalar coefficients instead of 256 branch evaluations.

## Where the cycles are

At a valuation level k, contract the two terminals together and contract every edge of strictly greater valuation on that axis. Read each selected edge of valuation exactly k in this multigraph. In a normalized potential correction, its k-th layer is now a binary coboundary. Contributions from lower tree levels vanish on that edge because the corresponding tree path uses levels at least k. A cycle has zero pairing with a coboundary, including the two-edge cycle made by parallel edges. The four relevant supports are:

| axis and valuation | cycle decomposition (tile labels) |
|---|---|
| width, 0 | four parallel edges 8, 9, 11, 13 between the two contracted vertices named 6888 and 11088 |
| width, 1 | parallel pairs {6,7} and {10,12}, both through the boundary component |
| half-height, 7 | parallel pairs {6,7} and {10,12} |
| half-height, 8 | actual four-cycle on 8, 9, 11, 13, using levels 2130 → 3282 → 4818 → 6930 → 2130 in the source's unhalved labels |

This proves that an eleventh-bit correction cannot change the witness sum. It does not alone prove that the sum is nonzero at every tenth-bit solution.

## Seven coefficients suffice for the residual

Write (x,y) for the normalized odd side units at one mod-1024 solution. The other first correction bits are indexed by the kernel of the tenth-bit equations in the weighted tree chart. Write a correction as (x+2a,y+2b) with (a,b) an integer sum of chosen kernel basis representatives. This is equivalent to taking their XOR in that chart up to a next-bit correction, which was just proved invisible to the witness.

The divided residual on S={6,…,13}, modulo 2, is
```
Σ_S (xy−17325)/4 + Σ_S [(ay+bx)/2 + ab].
```
Each half in the latter sum is integral since a+b is even on each tile. In the tree ordering of the cited replay the kernel masks are 30720, 33280, 66560, 131328, 262272, 524352, 1048592, 2097184. The last five generators are zero mod 4 on both axes throughout S. Thus the polynomial depends only on the first three. The constant is one; the three linear and three mixed coefficients vanish. Here is the small check, restricting the cited weighted tree vectors to the eight named tiles.

```js
const x=[1,7,7,5,5,7,7,7], y=[1,3,7,1,5,7,3,7];
const G=[[[0,0,1,3,0,3,0,3],[0,2,1,1,0,1,2,3]],[[1,3,0,2,0,2,0,2],[1,1,0,0,0,0,0,0]],[[0,0,0,2,1,0,3,0],[0,0,0,0,1,0,1,0]]];
const sum=f=>x.reduce((s,_,i)=>s+f(i),0);
const constant=sum(i=>(x[i]*y[i]-17325)/4);
if(!Number.isInteger(constant)||!(constant&1))throw Error("constant");
for(const [a,b] of G){
 if(a.some((v,i)=>(v+b[i])&1))throw Error("kernel");
 if(sum(i=>(a[i]*y[i]+b[i]*x[i])/2+a[i]*b[i])&1)throw Error("linear");
}
for(let j=0;j<3;j++)for(let k=j+1;k<3;k++){
 const [a,b]=G[j],[c,d]=G[k];
 if(sum(i=>a[i]*d[i]+b[i]*c[i])&1)throw Error("mixed");
}
```

Hence the undivided normalized area residual sum is 4 mod 8 in every branch, as in the original certificate. The filtered cycles are what make it invariant under the attempted next lift; the small quadratic check is what sets its value.
