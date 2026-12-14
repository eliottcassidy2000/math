# Linear-size score-preserving scaffold with logarithmic connectivity

**Theorem.** Let \(G\) be a bounded-degree \(n\)-vertex base with exactly one triangle on every edge. Assume its nonmovable fibers all have size one, that size one is in the alphabet, and all movable fibers have size at least two. For \(n\ge9\) there is a score-preserving extension with \(O(n)\) base vertices, vertex connectivity at least \(\lfloor\log_3 n\rfloor\), and maximum degree \(O(\log n)\). The original eligible graph and alphabet do not change. Every balanced unit move has the same full edge gain, not just the same membership in a target slice. The constants may depend on the original degree bound, not on the fiber sizes. This is a compact-lift construction, not an Erdős #600 solution.

In the [private-light Hamming scaffold](https://github.com/eliottcassidy2000/math/blob/524f55fe4cf5806d338ce1101af004d3dfcb5ea1/research/erdos600_score_preserving_ternary_hamming_scaffold_20261214.md), demanding distance three from *every* other mark and reserving private lights for *every* new contact both cost space. The two requirements can be relaxed independently.

## Reuse the light sites, but not the light edges

Set \(c=\lfloor\log_3 n\rfloor\) and \(t=\lceil c/2\rceil\). Properly color the graph of movable vertices using a bounded number of colors. For each color allocate a separate binary cube \(Q_m\), \(m=\lceil\log_2(8n)\rceil\), of new fixed size-one sites. In direction \(i\), group edges by the parity of the other \(m-1\) bits. Each class is an **induced matching in the full cube**: different chosen tails differ in at least two non-\(i\) coordinates, so no two endpoints from distinct selected edges are adjacent. Each of the \(2m\) classes has \(2^{m-2}\) edges. Partition each class into edge-disjoint \(t\)-edge packets, ignoring its remainder. Since \(2^{m-2}\ge 2t\), the number of packets is at least \(m2^{m-2}/t\), larger than \(n\).

Assign each movable vertex a unique packet in the pool for its color. Keep just assigned cube edges and join the center to all \(2t\) endpoints of its packet. Retain any unused cube vertices as fixed sites for the next step. Now:

- A retained light edge belongs to a unique packet. Another center cannot see both endpoints: its support induces just its own packet edges in the original cube. The pool itself is triangle-free.
- Each new spoke has precisely its packet partner as a page. A triangle with two old movable vertices and a new light vertex would need adjacent centers of one color, which is impossible.
- Old light sites have no edges to the new pools yet, so no other old triangles are changed.

Every movable weighted degree rises by the same \(2t\); the added score is \(2t\sum_v x_v=0\) on balance. The eligible graph is unchanged. Each new pool vertex has at most \(m\) light neighbors and at most \(m\) movable neighbors, because each center incident to it uses a different incident cube edge. The cost is \(O(n)\) sites even though each movable vertex now has at least \(c\) fixed neighbors.

## Only adjacent marks require distance three

The fixed-size-one graph now has bounded chromatic number \(\chi\): it is the disjoint union of the original bounded-degree light graph and subgraphs of bipartite cubes. Properly color it. Let \(L\) be the number of light sites. In a ternary cube take a prefix of length \(3\lceil\log_3\chi\rceil\): encode each light color in base three, and repeat each digit three times. Use a suffix of length \(s\ge c\), chosen minimally with \(3^{s-1}\ge L\), and assign each light site a distinct suffix of coordinate sum zero modulo three. Identify every light site with its full prefix–suffix mark. The ambient dimension is \(D=s+3\lceil\log_3\chi\rceil\). The host has \(3^D=O(L+3^c)=O(n)\) sites.

All marks are at distance at least two. The marks at the ends of an **old light edge** differ in color and hence are at distance at least three. These are exactly the sufficient conditions: two old edges and one host edge would require adjacent marks; one old edge and two host edges would require old-adjacent marks with a common host neighbor. Neither occurs. Every host edge has one page within its ternary coordinate line. The host creates no movable neighbor, so the score function stays unchanged.

The ternary host is at least \(D\)-vertex-connected. For completeness, induct on dimension using its three copies of the previous dimension. If every layer loses fewer than \(D-1\) vertices, each layer remains connected and the matchings between layers survive; if a layer loses \(D-1\) vertices, both others are intact and every survivor in that layer has a cross-layer neighbor. Dimension one is a triangle. After fewer than \(c\) deletions the host therefore remains connected and each surviving movable vertex keeps at least one of its \(2t\) fixed neighbors. This proves \(c\)-connectivity. Degrees are at most the earlier degree plus \(2D\) at marked lights (and \(2D\) at unmarked host sites), giving \(O(\log n)\). In particular logarithmic maximum degree is the correct order for this connectivity target.

The result plugs into the [bounded-degree dyadic even-path reduction](https://github.com/eliottcassidy2000/math/blob/bfb0cee68a226c3a5c5592fdd44b6e412efef0ae/research/erdos600_exact_score_hardness_connected_degree_four_path_alphabet_20261214.md) with **constant-factor base-vertex overhead**, preserving its alphabet and parsimonious exact score. The upgraded full base is not asserted to be outerplanar or degree four; its movable paths are unchanged.

## Archive transfers and finite test

- [Joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md): retain which partners share the endpoint, not a uniformly padded pair budget. Here only old light edges need the full distance-three guard.
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md): color the contact before applying a separator, rather than requiring the separator on every pair.
- [Balance-first spherical labels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/balance-first-spherical-labels.md): all eligible signs are retained; balance kills just the uniform additional term. The induced matching construction is a different way to make that term cheap.

The elementary replay checks the two local separation lemmas: 66 marked pairs and 336 induced three-edge packets.

```js
console.log((() => {

// K3^m coordinates; prefix tags repeat the color, suffix has ternary sum zero.
const q=4, m=2, cap=3**m, stride=3**3, order=stride*3*cap;
const old=Array.from({length:12},(_,i)=>({c:Math.floor(i/4), j:i%4}));
const cubeSuffix=Array.from({length:3**3},(_,i)=>i).filter(i=>
 (i%3+Math.floor(i/3)%3+Math.floor(i/9)%3)%3===0);
const word=({c,j})=>13*c+27*cubeSuffix[j];
const dist=(a,b)=>{let d=0;for(let r=0;r<6;r++){d+=a%3!==b%3;a=Math.floor(a/3);b=Math.floor(b/3);}return d;};
let pairs=0;for(let i=0;i<old.length;i++)for(let j=0;j<i;j++){
 const d=dist(word(old[i]),word(old[j]));
 if(d<(old[i].c===old[j].c?2:3))throw Error("bad marking");pairs++;
}
// Verify hypercube matching packets as induced matchings in the full cube.
let packets=0, edges=0;
const t=3,n=8;
for(let p=0;p<n;p++)for(let parity=0;parity<2;parity++){
 const set=[];for(let x=0;x<2**n;x++)if(!(x>>p&1)&&((x.toString(2).split("1").length-1)%2===parity))set.push([x,x^(1<<p)]);
 for(let j=0;j+t<=set.length;j+=t){
  const e=set.slice(j,j+t);packets++;edges+=t;
  for(let l=0;l<t;l++)for(let k=0;k<l;k++)for(const a of e[l])for(const b of e[k]){
   const z=a^b;if((z&(z-1))===0)throw Error("extra edge in matching");
  }
 }
}
return {pairs,packets,edges};
})());
```
