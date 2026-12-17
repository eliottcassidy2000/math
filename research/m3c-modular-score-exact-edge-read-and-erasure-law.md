# Exact edge-read budget for the modular M3c score ambiguity

The [modular score–circulation calculation](https://github.com/eliottcassidy2000/math/blob/6db8fc4fa0ed9e3cb36adf1712f0da315bca4b32/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md) leaves g^(n−2) edge charts after every vertex divergence and every named triangle sum have been read, where g=gcd(n,N). Which extra *individual edge readings* actually remove that ambiguity? This has an exact component-size law. It is the modular score problem, distinct from the [nonunit pivot's Smith-type composition law](https://github.com/eliottcassidy2000/abstract-structures/blob/4d010b62610740388cc6af74d497edb4b16256f7/concepts/guarded-computation/frieze-nonunit-pivot-sl2-orbits-and-marked-return-group.md).

Assume a nonempty observation fiber. Form the undirected graph F of additional edges read, keeping isolated vertices, and let its component sizes be s₁,…,s_c, with the anchor in component 1. If c=1 the remaining fiber has size one. Otherwise it has size
```
g^(c−2) · gcd(g,s₂,…,s_c).
```
The gcd is unchanged if s₁ is also included, since g divides the sum n.

**Proof.** Two edge charts with identical triangles differ by a gradient of an anchored potential t. Equal divergences give n t_i=0 and Σt_i=0 modulo N (use the anchor t_o=0). Write t_i=(N/g)y_i with y_i modulo g. Reading a named edge identifies its two y-values. Thus y is constant on each component, with constant zero on the anchor's component. The only remaining equation is Σ_{j≥2}s_j y_j=0 mod g. Its image has size g/gcd(g,s₂,…,s_c), giving the count. This is an affine fiber result: a realized reading is one translation of the same kernel, so the count does not depend on the returned values.

## Sharp consequences

If g>1, unique recovery requires either a connected read graph or exactly two components of sizes coprime to g. The minimum number of distinct individual edge reads is **n−2**, attained by a tree on n−1 vertices leaving one vertex isolated. A connected graph spends at least n−1 reads. The lower bound also holds for adaptive exact querying: every potential sequence of fewer than n−2 answers has a final read graph with at least three components and a nontrivial kernel. If g=1 no readings are needed.

Tolerating one erased edge requires **n−1** fixed distinct reads for n≥3 and g>1. The lower bound follows by erasing a read and applying n−2. A full star attains it: erasing any spoke leaves a single isolated vertex and a tree on the rest. Among spanning trees, a minimal bank works iff *every* edge cut splits off a size coprime to g. To see necessity of the tree, if the bank is disconnected and already fails without erasure, there is nothing to prove. Otherwise it has two components. With n−1 edges it has exactly one excess edge over a forest: if a bridge exists, erasing it produces three components; if none exists it is one cycle plus an isolated vertex. In the latter case erasing any cycle edge leaves a tree on n−1 vertices and one isolated vertex, which also works. Thus the full list of minimal banks is the stated spanning trees **together with** a cycle on n−1 vertices and one isolated vertex (the cycle option needs n≥4 in a simple graph).

For n=4, N=4, the path with four vertices fails the one-erasure test at its middle edge: the two remaining components both have size 2, leaving a two-element ambiguity. A star, or a triangle and an isolated vertex, succeeds at the same cost. This distinguishes structural read placement from the count of original modular return classes. It does not solve an unknown weighted tournament or force a physical tiling boundary.

## Replay
```js
for(const [n,g] of [[4,2],[4,4],[5,5],[6,2],[6,3]]){
 for(let mask=0;mask<1<<(n*(n-1)/2);mask+=1+(n>5?113:0)){
  let e=0;const P=Array.from({length:n},(_,i)=>i),F=[];
  const root=i=>P[i]===i?i:root(P[i]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((mask>>e++)&1){P[root(i)]=root(j);F.push([i,j]);}
  const C=new Map();for(let i=0;i<n;i++){let k=root(i);C.set(k,(C.get(k)??0)+1);}
  const G=(a,b)=>b?G(b,a%b):a;
  const expected=C.size===1?1:g**(C.size-2)*[...C.values()].reduce(G,g);
  let count=0;
  for(let b=0;b<g**(n-1);b++){
   let t=b,y=[0];for(let i=1;i<n;i++){y.push(t%g);t=Math.floor(t/g);}
   if(y.reduce((a,b)=>a+b)%g===0&&F.every(([i,j])=>y[i]===y[j]))count++;
  }
  if(count!==expected)throw Error('fiber size');
 }
}
```
