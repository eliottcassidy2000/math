# Exact interval-XOR budgets for a pure capped run

The [two-step mixed certificate](https://github.com/eliottcassidy2000/each-problem/commit/b5393172dc8849b19644db844cd3c02e5a5036f3) charges L−1 contiguous XORs on an unblocked even run of length L. Here is the exact clean law at **every** depth for a supplied *pure* run: its heights are 0 or a common top height H>0, and there are no supplied intermediate separators. Normalize heights by H to binary x. Certifying dropout at depth t means deciding whether D^t x=0 inside this run. This does not certify the cap or the purity of a prime run.

Write N=L+1, v=t+1, and let P and Q be the least and the greatest powers of two respectively with Q≤v≤P. If N≥P, the clean contiguous-XOR price is **N−Q**. The arbitrary-XOR price is N−v, so the restriction adds exactly v−Q queries. It costs nothing when v is dyadic and removes up to nearly half a period of savings when v lies just below the next power. For example, at depth six with L≥7, the clean prices are L−3 (intervals) versus L−6 (arbitrary). Depth two recovers L−1 versus L−2.

## Prefix graph and power-of-two lower bound

Use prefix variables z_0=0 and x_i=z_i+z_(i+1). A contiguous XOR is an edge of the graph on the N prefix vertices. Differences not seen by its bank are exactly prefix shifts constant on each connected component, with the root component held fixed. The bank decides dropout iff the indicator of every component belongs to the kernel of D^v on prefix words. The root component also belongs once the others do, because the all-ones word is in that kernel. Equivalently this tests whether the clean accepting label remains accepting over its whole bank fiber. A tree on each component uses N minus the number of components reads; adaptive selection cannot improve that count along an accepting path.

The residue classes modulo Q give Q legal components, since their indicators are Q-periodic and D^Q=1+T^Q. For the upper bound on the number of components, every scalar component indicator is determined by its first v values, by the unit extreme coefficient of D^v. In particular every nonempty component meets the first P positions. If v=P, this already limits the number to P. If v<P, then v≤P−1 and D^(P−1) is the XOR of all P positions in a window. Every component meets the first such window evenly, so it must occupy at least two positions there. At most P/2=Q components can occur. This proves the clean formula. The arbitrary count follows from the rank N−v of the truncated difference checks.

## Distinct interval probes with one fault

For v<P and N≥P, **one erasure costs N interval queries; one wrong answer costs ceil(3N/2)**. The same formulas hold if v=P and N≥2P (and N≥4). For these ranges every single prefix-vertex flip violates the dropout checks: when v<P use a P-window containing it; when v=P the equation z_i=z_(i+P) catches it at a paired position. Thus the bank must have degree at least two, respectively three, at every vertex, from the necessary safe/unsafe report distance of two or three.

A simple cycle attains the erasure bound. For a wrong reply take a three-edge-connected graph with ceil(3N/2) edges. For even N≥4, take a cycle plus antipodal matching: a cut with only two cycle edges is a cyclic interval or its complement, and the matching crosses it. For odd N≥5, subdivide one edge of the construction on N−1 vertices and join the new vertex to a third old vertex. Every cut that splits old vertices preserves at least the old cut size; a cut isolating the new one has three edges. In either bank every nonconstant prefix shift is detectable at the claimed distance, hence definitely every one that changes dropout status. No repeated interval is used.

Replay independently partitions prefix coordinates into the maximum number of kernel supports (49 parameter pairs), then checks 16,348 nontrivial cuts of the example fault graphs. All statements are for a supplied pure run, not the hybrid separator optimization on a particular prime row.

```js
function pc(v){let n=0;for(;v;v&=v-1)n++;return n}
function group(n,v){
 const B=(1<<n)-1, good=new Uint8Array(B+1);
 for(let w=0;w<=B;w++){let z=w;for(let i=0;i<v;i++)z^=z>>1;good[w]=+(z%2**(n-v)===0);}
 const M=Int16Array.from({length:B+1},()=>-100);M[0]=0;
 for(let w=1;w<=B;w++){
  const q=w&-w;for(let a=w;a;a=(a-1)&w)if((a&q)&&good[a])M[w]=Math.max(M[w],1+M[w^a]);
 }return M[B];
}
let instances=0, graphs=0;
for(let v=2;v<=12;v++)for(let n=2**Math.ceil(Math.log2(v));n<=12;n++){
 const Q=2**Math.floor(Math.log2(v));if(group(n,v)!==Q)throw Error([n,v,group(n,v),Q]);instances++;
}
function bank(n){
 if(n%2===0)return [...Array.from({length:n},(_,i)=>[i,(i+1)%n]),...Array.from({length:n/2},(_,i)=>[i,i+n/2])];
 return [...bank(n-1).slice(1),[0,n-1],[n-1,1],[n-1,2]];
}
for(let n=4;n<=13;n++){
 const E=bank(n);if(E.length!==Math.ceil(3*n/2))throw Error(E);
 for(let w=1;w<1<<n;w++){if(w===(1<<n)-1)continue;let d=0;for(let [u,v] of E)d+=((w>>u)^(w>>v))&1;if(d<3)throw Error([n,w,d]);graphs++;}
}
console.log({instances,graphs});
```
