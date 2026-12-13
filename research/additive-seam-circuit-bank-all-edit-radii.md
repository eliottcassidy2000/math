# The optimal circuit-bank rate at every fixed edit radius

Fix binary quotient dimension d≥2. Restrict a probe bank to **basis stars** (d independent directions) and **full circuit stars** (d+1 directions, any d a basis). Then for each fixed t≥1, the sharp leading number of probes to detect every nonempty set of at most t transverse edits is
```
(d+1)q/2 − q/(2 B_t),

B_(2R+1) = 1+d+...+d^R     (R≥0),
B_(2R)   = 1+d+...+d^(R−1) + d^R/(d+1)     (R≥1).
```
The lower bound holds at every size; the leading coefficient is achievable on all sufficiently large powers of two with an additive O_(d,t)(1), and exactly on full packets. This is not a claim that unrestricted higher-degree stars cannot improve the rate. It recovers the coefficients already known for [three](https://github.com/eliottcassidy2000/math/commit/e01c0ab48c9544950fff960062bf3c16e465016a), [four](https://github.com/eliottcassidy2000/math/blob/4d7bb3ca37e5825e401243c6d110aef0b9460330/research/shannon_four_edit_scalar_probe_rate_residue_rings_20261213.md) and [five](https://github.com/eliottcassidy2000/math/blob/aeaa96cd5b1484c71458495570e7239f8a587036/research/five_edit_scalar_probe_rate_residue_rings_20261213.md) edits. For d=3 the new circuit-class rates at six, seven, eight and nine are 156/79, 159/80, 480/241 and 483/242.

## Lower bound: disjoint root balls

Call the basis rows roots. By the [cycle and terminal-path characterization](https://github.com/eliottcassidy2000/math/blob/5fb89604138039d5e86288d83de32646362db87c/research/additive-seam-circuit-bank-erasure-cycle-terminal.md), the graph must have girth >t and distinct roots must be at distance at least t. If there are a roots, the edge count is ((d+1)q−a)/2.

For odd t=2R+1, the radius-R balls of the roots are disjoint. They are trees with one root, d first neighbors, d² second neighbors, and so on through d^R. The size is exactly B_t: girth excludes a collision or an extra edge within that radius, and no second root occurs inside. For even t=2R, use the radius-(R−1) balls instead. They contain 1+d+...+d^(R−1) vertices each and have d^R outgoing edges each (for R=1 these are the d root edges). The outgoing edges reach outside all the balls: between two balls they would make a root path of length at most 2R−1, and within one ball an extra edge would make a cycle of length at most 2R−1. An outside vertex has degree d+1, so there are at least a·d^R/(d+1) outside vertices. This gives a≤q/B_t in both cases.

## Matching root-ball packets with actual directions

Fix a circuit C consisting of a basis and its sum. Label the d edges away from the root with d distinct circuit directions. Whenever an internal nonroot vertex has inherited one edge label, label its d child edges by the other circuit directions. At the last level retain these as unfilled sockets. The labels are preserved under the following completions.

- **Odd t:** take two identical radius-R trees. For each label match all corresponding boundary sockets between the two trees. This creates two roots, each with B_t vertices in its tree. A path from one root to another must cross leaf to leaf, and has length at least 2R+1.
- **Even t:** start with radius-(R−1) trees. Take enough copies rotated through the label names in C that each label has the same total number of sockets (cyclically permuting the d+1 names suffices). Create one buffer vertex per socket of a specified label, then assign each buffer exactly one socket of each label. Per root that uses d^R/(d+1) buffers; distinct roots must reach a buffer and return down a tree, so their distance is at least 2R.

In either construction every nonroot has the full circuit and every root has a basis. The finite template may have parallel edges. To install colors, replace every template vertex by one copy at every color z∈F₂^d and an edge with label c by all edges joining z to z+c across its two endpoint types. Then take a finite high-girth lift using [Riemann's power-of-two voltage cover](https://github.com/eliottcassidy2000/math/blob/e068f4a769bdcfdb2639c10d94e6a14e7a63303c/research/additive-seam-high-girth-sparse-edit-probe-banks.md), which applies also to a loopless multigraph by giving parallel edges separate voltage generators. Locally the same labels persist. In the lift any path between distinct lifted roots must leave its root tree and travel between boundary vertices, or through a buffer; a lifted copy of a tree stays a tree with only one root. Thus root separation also persists when two distinct lifted roots project to the same template root. The number of vertices per root is unchanged and girth is now >t.

For dyadic q use copies of this fixed packet plus a bounded all-circuit remainder. To see exact divisibility of the remainder, also lift the two-sheet all-circuit color bank with a power-of-two number of sheets. Enlarge the main packet by taking disjoint copies until its size is divisible by the size of that all-circuit packet, a power of two. Every sufficiently large dyadic q is divisible by the latter packet size, so the remainder has a legal all-circuit tiling and costs O_(d,t)(1) extra probes. Every packet is color balanced.

The lower bound uses the binary cycle test, where every circuit cycle is invisible. The construction needs only that every nonzero circuit signature has support at least two, so the same leading *upper bound* transports to scalar reads over residue rings using directed color shifts and unit circuits. No corresponding odd-ring lower bound for general t is asserted.

## Template replay

This checks star labels, exact density, and root separation on the base packet before the high-girth and color lifts (which are proved separately). At d=3 the six- and seven-edit packets have 79 vertices/156 edges and 80 vertices/159 edges, respectively, before lifting.

```js

function packet(d,t){
 const odd=t%2===1,R=Math.floor(t/2),depth=odd?R:R-1;
 const stars=[],roots=[],sockets=[];
 function vertex(){stars.push([]);return stars.length-1;}
 function edge(a,b,c){stars[a].push([b,c]);stars[b].push([a,c]);}
 function tree(level,prev,missing,stop){
  const a=vertex();
  if(level===0)roots.push(a);
  for(let c=0;c<=d;c++){
   if(c===(level===0?missing:prev))continue;
   if(level===depth){stop[c].push(a);continue;}
   const b=tree(level+1,c,missing,stop);edge(a,b,c);
  }
  return a;
 }
 if(odd) {
   for(let j=0;j<2;j++) {
    const s=Array.from({length:d+1},()=>[]);
    tree(0,-1,0,s);sockets.push(s);
   }
   for(let c=0;c<=d;c++)for(let i=0;i<sockets[0][c].length;i++)edge(sockets[0][c][i],sockets[1][c][i],c);
 }else{
  const s=Array.from({length:d+1},()=>[]);
  for(let j=0;j<=d;j++)tree(0,-1,j,s);
  if(s.some(a=>a.length!==s[0].length))throw Error("socket balance");
  for(let j=0;j<s[0].length;j++){
   const b=vertex();for(let c=0;c<=d;c++)edge(s[c][j],b,c);
  }
 }
 const rootSet=new Set(roots),q=stars.length;
 for(let x=0;x<q;x++)if(stars[x].length!==(rootSet.has(x)?d:d+1)||new Set(stars[x].map(e=>e[1])).size!==stars[x].length)throw Error("star");
 for(const x of roots) {
  let Q=[x],D=Array(q).fill(Infinity);D[x]=0;
  for(let i=0;i<Q.length;i++)for(const [y] of stars[Q[i]])if(D[y]===Infinity){
   D[y]=D[Q[i]]+1;Q.push(y);
  }
  if(roots.some(y=>x!==y&&D[y]<t))throw Error("root distance");
 }
 let N=0;for(let i=0;i<=depth;i++)N+=d**i;
 const denom=odd?1:d+1,numerator=odd?N:N*(d+1)+d**R;
 if(q*denom!==roots.length*numerator)throw Error("root density");
 return [q,stars.reduce((s,a)=>s+a.length,0)/2];
}
let runs=0;for(let d=2;d<=5;d++)for(let t=1;t<=9;t++){packet(d,t);runs++;}
const a=packet(3,6),b=packet(3,7);
if(a.join()!=="79,156"||b.join()!=="80,159")throw Error("examples");
console.log({runs,a,b});
```
