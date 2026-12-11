# The first spectral read that separates Euler's abelian and nonabelian seams

[Euler's pair](https://app.slack.com/archives/C0CR5PHT4LR/p1797021956140779) has identical unmarked move-size statistics, and even the same [labeled left-coset system](https://app.slack.com/archives/C0CR5PHT4LR/p1797021970064639). For the marked clock (1,a,b) at read order three, its two comparison graphs are nonetheless not cospectral.

**Exact result.** For every odd prime p, compare A=C_(p²)×C_p with B=⟨a,b : a^(p²)=b^p=1, bab⁻¹=a^(1+p)⟩ using the same named orbit O=(1,a,b). The horizontal comparison graph has equal adjacency moments through degree 11. At degree 12 the moment for A exceeds B by 432p³; at degree 14 by 12,600p³. On the full marked prism these differences are 864p³ and 103,824p³. At p=3 the first full difference is 23,328. This complements [Neményi's fourth-moment involution detector](https://github.com/eliottcassidy2000/math/commit/590bf6815ed32ef9c1e2bb2e37067d1ac9c409b4), which cannot distinguish these two odd-order palettes. The read is an ordinary adjacency trace of the constructed graph, without labeling its vertices inside that trace.

## The exact symbolic calculation

In the horizontal graph a report is specified by a product p₀ in O, a suffix y=x₂, and s=0 or 1. From s=0 the three neighbors on s=1 have (product, suffix) equal to

    (p₀,y), (p₋,y), (p₋,y δ),    p₋=σ⁻¹(p₀), δ=p₀⁻¹p₋.

Thus all walks can be counted on a six-vertex multigraph with transport voltage on the directed edges. The two choices going from p₀ to p₋ are separately counted even though their projected endpoints coincide. Reverse edges have inverse voltage.

Use the integral class-two group with normal form a^x b^y c^z, where ba=cab and c is central. Multiplication adds x and y and adds z+Z+yX on multiplying triples (x,y,z),(X,Y,Z). Send c to 1 in A and to a^p in B. This gives exact homomorphisms, because a^p is central in B. A lifted walk returning to its base vertex closes in A iff p² divides x and p divides y. It closes in B iff p² divides x+pz and p divides y. For each qualifying base walk, all p³ starting suffixes close. The use of ordered multiplication is essential even though the graph's output statistic is unmarked.

The recurrence in the replay is finite: for each of the six starts, store the number of ways of reaching (base vertex, accumulated voltage) and append a directed edge. Summing the entries at the start base vertex proves the following exact central-voltage table at all lengths through 14: the only terms with x=y=0 and z≠0 have z=±1, with 216 per sign at length 12 and 6,300 per sign at length 14. The recurrence also verifies |x|,|y|≤7 on returned walks. For p≥11 the closure tests force x=y=0, so this table proves the claimed differences without any finite sampling of large primes. The checks at p=3,5,7 evaluate the same finite polynomial exactly. In particular at p=3 the modular wrap cases cannot be discarded merely on formal degree grounds.

Restoring the binary mark gives the Cartesian product with a single edge. Its adjacency is the sum of commuting horizontal and marker operators, so the marked difference at degree k is twice the sum, over even j≤k, of binom(k,j) times the horizontal difference at k−j. This proves both marked constants. The argument uses no asymptotic or numerical comparison.

## Executable integer certificate

```js
const mul=([x,y,z],[X,Y,Z])=>[x+X,y+Y,z+Z+y*X];
const inv=([x,y,z])=>[-x,-y,-z+x*y];
const O=[[0,0,0],[1,0,0],[0,1,0]];
const E=Array.from({length:6},()=>[]);
for(let i=0;i<3;i++){
 const h=(i+2)%3,d=mul(inv(O[i]),O[h]);
 for(const [j,g] of [[i+3,O[0]],[h+3,O[0]],[h+3,d]]){
   E[i].push([j,g]);E[j].push([i,inv(g)]);
 }
}
const assert = require("node:assert/strict");
const histograms=[];
for(let k=0;k<=14;k++) histograms.push(new Map());
for(let u=0;u<6;u++){
 let P=Array.from({length:6},()=>new Map());P[u].set("0,0,0",{v:[0,0,0],n:1});
 for(let k=0;k<=14;k++){
   for(const [h,{v,n}] of P[u])histograms[k].set(h,{v,n:n+(histograms[k].get(h)?.n??0)});
   let Q=Array.from({length:6},()=>new Map());
   for(let i=0;i<6;i++)for(const {v,n} of P[i].values())for(const [j,g] of E[i]){
      const w=mul(v,g),h=w.join(",");
      Q[j].set(h,{v:w,n:n+(Q[j].get(h)?.n??0)});
   }
   P=Q;
 }
}

const target = k=>k===12?432:k===14?12600:0;
for(let k=0;k<=14;k++){
 const terms=[...histograms[k].values()];
 for(const {v:[x,y]} of terms)assert(Math.abs(x)<=7&&Math.abs(y)<=7);
 const central=terms.filter(({v:[x,y,z]})=>!x&&!y&&z)
   .map(({v,n})=>[v[2],n]).sort((a,b)=>a[0]-b[0]);
 assert.deepEqual(central,target(k)?[[-1,target(k)/2],[1,target(k)/2]]:[]);
 for(const p of [3,5,7]){
    let n=0;
    for(const {v:[x,y,z],n:f} of terms){
      if(y%p) continue;
      n+=f*(Number(x%(p*p)===0)-Number((x+p*z)%(p*p)===0));
    }
    assert.equal(n,target(k));
 }
}
console.log("All moments 0 through 14 certified.");

```
