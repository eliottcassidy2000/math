# The 3–4–5 square-sum rotation realizes the Henriksson packet determinant

**Proved finite dictionary.** The analytic side is the model factor appearing in [Henriksson, arXiv-independent Hexagon version](https://hexagonmath.org/pdf/2612.03876v1), Proposition 5.2. The graph side starts from [THM-4510's reflection orbits and Pythagorean zigzags](https://github.com/eliottcassidy2000/math/blob/e34a31e05585719a17565c1ab8acc35c44db7054/05-knowledge/results/procgen_sumgraph_20260926_reflection_orbits.md). Neither the graph identity nor its generalization replaces the prime-window or Fourier repair estimates.
     
## From square-sum edges to an exact winding determinant

Use the primitive triple s²+t²=u² with s<t, and put a=s², b=t², c=u²=a+b. The inherited reflection maps are R_j(x)=j−x. On the b-slot address circle Z/b, use representatives x=1,…,b. Lift the square-sum two-step return by
     
    R_c R_b(x) = x+a      for x≤b−a,
    R_a R_b(x) = x+a−b    for x>b−a.
     
This is the completed rotation; fixed points and boundary points of the actual graph are not edges. Call the second branch a wrap and give its directed edge weight N; give the other branch weight 1. Write W for the resulting weighted permutation operator. There are exactly a wrap edges. Then
     
    det(I−XW) = (1−N^(a/g) X^(b/g))^g,     g=gcd(a,b).
     
Indeed there are g orbits of b/g slots under translation by a modulo b. Summing the ordinary integer increments along one closed orbit gives zero. If it wraps h times, this sum is (b/g)a−bh, so it wraps exactly a/g times. Each orbit contributes one weighted-cycle factor to the determinant. This also shows why changing the sign on any one edge of a single orbit changes the phase of its roots, rather than their radial scale. If desired, diagonal scaling gauges every positive edge weight on that orbit to the same number N^(a/b), since the product is unchanged.
     
For (s,t,u)=(3,4,5) the integer representatives are 1,…,16 and the wrap inputs are 8,…,16, exactly nine. With X=N^(−z) this yields **the actual model factor** 1−N^(9−16z), not just the numerical equality 9+16=25. The 25 target is the upper complementary reflection; it is not the size of this rotation. Its Pythagorean decomposition gives both the modulus 16 and the winding count 9. Primitivity gives one orbit and simple model roots. A negatively weighted marked edge changes the model phase by half a turn. This is compatible with [the opposite signed analytic packets](https://github.com/eliottcassidy2000/math/blob/308614147cd1b0c6cb938d7269ae5b48fe32735b/research/henriksson-opposite-prime-packets-square-trace-and-aliquot-firewall.md), without identifying the rectangle's analytical error with a finite square-sum perturbation.
     
In the true {9,16,25} graph on 1,…,16, the chosen two-step stencil is legal at all but **two** starting addresses: 8 is fixed by the first reflection, and 16 is sent to zero. They are marked ports in the cyclic completion, not extra real square-sum edges. For example the marked prime 11 uses the legal wrap 11→5→4, successively reflecting in 16 and 9.

## The first twelve nodes and the 16–17–18 edge sweep

In an induced graph on [n] the largest distinct-vertex sum is 2n−1. Thus the first twelve vertices cannot show any 25-edge. The first such edge is {12,13}; the full reflection matching on 1,…,24 has twelve edges. At the upper end of the first window, appending n=16,17,18 adds **one** edge each, always the 25-reflection edge:
     
| New vertex | Neighbor | Old role of neighbor | New effect |
|---:|---:|---|---|
| 16 | 9 | old endpoint, because the 9-reflection would hit 0 | endpoint extends |
| 17 | 8 | old endpoint, because the 16-reflection fixes 8 | other endpoint extends |
| 18 | 7 | interior, already joined to 2 and 9 | first branch; three leaves |
     
The baseline path at n=15 has endpoints 8 and 9 by the inherited theorem. It follows immediately that these three transitions are, respectively, extension, extension, and branching. All three enlarged graphs in the three-target chart are trees and have n−1 edges: vertex and edge totals do not register the branch. A fourth walk trace does. A tree has tr(A^4)=2|E|+4 Σ_v choose(deg(v),2), by the two kinds of closed length-four walks. The 18-vertex graph gives 102 against 98 for the 18-vertex path. This is an exact use of a quartic report at the node-to-edge switch, not an RH sign criterion.
     
## The same square 25 closes the marked 11 port

The [September odd-square bracket theorem](https://github.com/eliottcassidy2000/math/blob/4e8f39478a1b5b3cddd3c3374d3512f05324569f/05-knowledge/results/procgen_numerology_20260923_odd_square_brackets.md) gives exactly p=2,3,11 whose doubles remain in the same consecutive-odd-square chamber as p. The chambers are (1,9] and (9,25], so their upper reflecting walls belong to the same chart just used. Reflect the doubles in their own upper wall:
     
    R_9(2·2)=5,      R_9(2·3)=3,      R_25(2·11)=3.
     
The 11 port is particularly rigid. Its two-step square-sum wrap reads 5 then 4, while the reflected double reads 3. That stamped triangle is uniquely forced, not selected from many successes, **under the explicit leg/port conditions** below.

For a positive integer Pythagorean triple s<t<u, require
     
    R_(t²)(p)=u,      R_(s²)(u)=t,      R_(u²)(2p)=s.
     
Then u+t=s²; the Pythagorean identity gives u−t=1. Hence t=(s²−1)/2 and u=(s²+1)/2. Eliminating p using the first and third relations and u²=s²+t² gives t²=2s²+1−s. Therefore
     
    0=s^4−10s²+4s−3=(s−3)(s³+3s²−s+1).
     
The cubic factor is positive for positive integers. So s=3, t=4, u=5, and p=t²−u=11. The marked double 22 lands at 3 under the **same** upper reflection used by the 16,17,18 sweep: as the vertex bound grows, its actual edge {3,22} enters the chart at 22. This proves a simultaneous chamber/reflection closure, not a claim that the older bracket definition required any such leg marks.

The [November 2–3–11 relative clock](https://github.com/eliottcassidy2000/math/blob/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2/05-knowledge/results/prime_brackets_collatz_2311_20261122/README.md) supplies a separate, useful marked-return comparison. The same 11 here is selected by exact additive reflections; the modular computation there keeps 3's order-5 return stable modulo 121. The graph does not identify those two clocks, but the reflection p→2p→R_25(2p) supplies an explicit link between the chamber and the 3-port before any modular reduction. The independent [aliquot square gates](https://github.com/eliottcassidy2000/math/commit/6bf443ebb958a0db49eb725e492b80f704133704) give the other useful view, s(p²)=1+p: at p=11 the ordinary proper-divisor sum is 12, exactly the last vertex before the first 25-edge, which then uses 12 as one endpoint. The arithmetic behind this equality is 11+1=12=(25−1)/2; it is a boundary identity of this marked chamber, not a statement about all prime-square aliquot values.
     
Three archive operations also used: [Gaussian infinitesimal rotation](https://github.com/eliottcassidy2000/math/commit/cd76cb416b25ef8019bfc8bf63ae15918bb1046e) motivates extracting the common scalar by conjugacy; [wedge wiring via line-graph addresses](https://github.com/eliottcassidy2000/math/commit/0a3d1038d4f6107b267239c9fc529db344bb4bc8) motivates reading a labeled edge rather than just vertex size; [negative Collatz clone clocks](https://github.com/eliottcassidy2000/math/commit/c91e7d49aa635d6794dac1de97c54d4989f3736a) motivates keeping the sign on the named return.
     
## Replay
     
```js
const A=require("node:assert/strict");
const R=(j,x)=>j-x;
for(let b=2;b<=80;b++)for(let a=1;a<b;a++){
  const gcd=(x,y)=>y?gcd(y,x%y):x, g=gcd(a,b),seen=new Set();
  let orbits=0;
  for(let x=1;x<=b;x++)if(!seen.has(x)){
    let y=x,w=0,k=0;
    do{seen.add(y);const wrap=y+a>b;w+=+wrap;k++;y+=a-(wrap?b:0);}while(y!==x);
    A.equal(k,b/g);A.equal(w,a/g);orbits++;
  }
  A.equal(orbits,g);
}
const G=n=>Array.from({length:n},(_,i)=>[9,16,25].map(s=>s-i-1).filter(y=>y>=1&&y<=n&&y!==i+1));
for(const [n,neighbor,degree,leaves] of [[16,9,1,2],[17,8,1,2],[18,7,2,3]]){
 A.deepEqual(G(n)[n-1],[neighbor]);A.equal(G(n-1)[neighbor-1].length,degree);
 A.equal(G(n).filter(v=>v.length===1).length,leaves);
}
A.deepEqual([R(16,11),R(9,R(16,11)),R(25,22)],[5,4,3]);
const deg=G(18).map(x=>x.length);
A.equal(deg.reduce((s,d)=>s+d+2*d*(d-1),0),102);
console.log("Checked 3160 weighted rotations and the 16/17/18/11 ports");
```
