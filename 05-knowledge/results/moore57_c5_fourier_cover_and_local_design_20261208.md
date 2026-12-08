# Exact global Fourier test for the degree-57 pentagon-cover route

This is conditional on the [matching-fiber architecture](plus400_projective_collatz_quartet_seams_20261208.md). It does not construct either the strongly regular quotient or the degree-57 graph. It sharpens the distinction between a compatible local clock and a compatible global arrangement.

## 1. The 1,300-square test is necessary and sufficient

Take any strongly regular Q with parameters (650,55,0,5), and put a five-cycle on each fiber. Between each pair of adjacent quotient vertices choose a reciprocal affine matching x→a x+b in F5 with a=±2; there are no edges between other fibers. These exactly are the candidate cross contacts that carry the internal pentagon to its complement. To see necessity, between two adjacent fibers the two ways to put an internal edge at one end of the direct matching, and the two ways to put it at the other end, must be disjoint. The matching therefore takes the source cycle to the opposite cycle on the five target slots. Every such isomorphism is affine with a=±2.

Choose ζ of order five. Fourier-transform each fiber, with modes x↦ζ^(kx), and group frequencies {±1}, {±2}. The internal pentagon has scalar eigenvalues λ=2cos(2π/5), μ=2cos(4π/5) on those two groups. A cross matching sends a source mode k to target mode l=k/a and multiplies it by ζ^(−lb). Thus it crosses the groups. On the nonconstant-frequency space the full adjacency is

    A_nc = [[λ I, V], [V*, μ I]],      V of size 1300×1300.

Every row of V has exactly 55 nonzero entries, each a fifth root. Since λ+μ=−1 and λ²+λ=μ²+μ=1, the Moore identity there holds **if and only if VV*=55I**. On fiber constants the adjacency is Q+2I; the SRG relation Q²=50I−5Q+5J gives (Q+2I)²+(Q+2I)=56I+5J, exactly the remaining piece. Hence the one orthogonality test is **necessary and sufficient in this architecture**. Each distinct row-pair test is exact over integers: group their common terms by the exponent modulo five; the inner product vanishes precisely when all five counts agree. This follows from the minimal polynomial of ζ. No floating eigenvalue tolerances are needed.

In the Petersen control the quotient K2 and a single complementary pentagon matching give VV*=I. In the Hoffman–Singleton control, K5,5 and x→(x+ij)/2 in five-cycle coordinates give VV*=5I, with both bands interpreted over the actual independent frequency sets. These are the same scalar formula d−2, not a degree-57 construction.

## 2. The local root design is feasible

Fix one root r of the putative 650-site quotient. Its 55 neighbors are point labels; its 594 nonneighbors give blocks N(r)∩N(w) of size five. Every pair of neighbors of r lies in four blocks, since they are nonadjacent to one another and their fifth common neighbor is r.

Use the matchings from r to import one common slot coordinate on the 55 neighbor fibers. For each w the five 2-step transports g_j from r through j to w form a sharply transitive set. Their affine multipliers are the same: relative permutations with different slopes would have a fixed point. Write the five maps as g_j(x)=a_w(x+c_wj). Then for two points j,k the four blocks give the nonzero differences c_wj−c_wk exactly once, since the fifth 2-step route between j and k passes through r and is the identity. This is a difference-resolved 2-(55,5,4) design. The phase incidence matrix M, with zeros outside incidences and ζ^(c_wj) on incidences, satisfies MM*=55I−J and has all column sums zero.

There is an explicit standalone model. Make the 55 points the pairs in F5×F11, and set ρ=3 of order five modulo 11. For parameters (u,v,x,y) in F5²×F11² and each color i∈F5, put the slot of color i on point (u+i v,x+ρ^i y). Any two slots of distinct colors determine the parameters uniquely, by two invertible linear systems. The 55 cases v=y=0 give constant point labels; every other block has five distinct point labels. Translating the colors cycles the nonconstant blocks in groups of five, so choose one representative per group to obtain 594 labeled blocks. The differences do not depend on which representative was chosen. The local test therefore has a solution: the possible obstruction is global, at the stage of matching these designs across different roots to satisfy VV*=55I.

## Replay

```js
const check=x=>{if(!x)throw Error("failed")};
const mod=(x,n)=>((x%n)+n)%n;
const r=[1,3,9,5,4];
let reps=new Map;
for(let u=0;u<5;u++)for(let v=0;v<5;v++)
 for(let x=0;x<11;x++)for(let y=0;y<11;y++)if(v||y){
  let b=Array.from({length:5},(_,i)=>11*mod(u+i*v,5)+mod(x+r[i]*y,11));
  let key=b.map((_,i)=>b.slice(i).concat(b.slice(0,i)).join(",")).sort()[0];
  check(new Set(b).size===5);reps.set(key,b);
 }
check(reps.size===594);
let D=new Uint8Array(55*55*5);
for(let b of reps.values())for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(i!==j)
  D[5*(55*b[i]+b[j])+mod(i-j,5)]++;
for(let i=0;i<55;i++)for(let j=0;j<55;j++)if(i!==j)
  for(let d=0;d<5;d++)check(D[5*(55*i+j)+d]===(d===0?0:1));
// Check the exact Fourier-row criterion on the K5,5 small control.
let adj=(i,j)=>i<5!==j<5;
let V=Array.from({length:20},()=>Array(20).fill(-1));
for(let dest=0;dest<10;dest++)for(let src=0;src<10;src++)if(adj(dest,src)){
  // First shore to second: z=(x+ij)/2. Reverse has slope 2.
  const i=Math.min(src,dest),j=Math.max(src,dest)-5;
  let a=src<5?3:2,b=src<5?mod(3*i*j,5):mod(-i*j,5);
  for(let k of [2,3]){
    let l=[1,4].find(x=>mod(a*x,5)===k);
    check(l!==undefined);
    V[2*dest+(l===1?0:1)][2*src+(k===2?0:1)]=mod(-l*b,5);
  }
}
for(let i=0;i<20;i++)for(let j=0;j<20;j++){
 let c=[0,0,0,0,0];
 for(let t=0;t<20;t++)if(V[i][t]>=0&&V[j][t]>=0)c[mod(V[i][t]-V[j][t],5)]++;
 check(i===j?c.join()==="5,0,0,0,0":c.every(x=>x===c[0]));
}
```
