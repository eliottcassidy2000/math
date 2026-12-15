# Exact near-full distinct line price in a projective-plane Witt chart

The [twofold distinct-surplus theorem](https://github.com/eliottcassidy2000/math/blob/cbff8f6b3852ca4df78c3afc81fde16d3c100ffc/research/project11-witt-twofold-surplus-shapes-distinct-realization.md) detects a gap between repeated and distinct labels in dimension three. The whole near-full load λ=q−1 has an exact price for every q. Begin with all q²+q+1 projective lines of PG(2,q), realized as distinct genuine punctures in the tight rank-one chart. An admissible deletion from this design may remove at most two lines at each point, since every point starts with q+1. Under duality the lines removed form an arc, a set of points with no three collinear. Hence the exact minimum remaining size is
```
q odd:   q²,
q even:  q²−1.
```

**Proof of the arc numbers.** An arc of size k has at least k−1 different lines through each of its points, giving k≤q+2. If equality holds, every line through any arc point meets a second arc point, so there are no tangents anywhere. Through a point outside the arc, its q+2 points are then partitioned into pairs, which forces q even. The nonsingular conic given by projective representatives (1,t,t²) and (0,0,1) has q+1 points and is an arc: a line intersects a quadratic in at most two, including infinity. In characteristic two add (0,1,0) (the common tangent point). All lines through that additional point have equation aX+cZ=0 and meet the original conic in exactly one point, since square is a permutation. Thus q+2 is attained for even q. These are the classical arc constructions; the new use here is identifying the exact robust marked bank via the complement.

For comparison the repeated-line bound from the [general load formula](https://github.com/eliottcassidy2000/math/blob/25ba377b1395ffc05f8821e2acda086e2afd68e5/research/project11-witt-line-obstructions-arbitrary-deletions.md) is λ(q+1)=q²−1 at the same λ=q−1 in dimension three. A pencil supplies q+1 lines per load unit and the multiset formula gives the matching lower bound. Thus the gap is one for odd q and zero for even q. In particular the q=3 twofold case needs nine distinct lines rather than eight repeated lines. This corrects the repeated-label arithmetic in the original version; the distinct-label proof is unchanged. The case q=2 is λ=1 and has no gap. This prices genuine distinct line labels under whole-puncture deletion; it is not a global gluing theorem.

The same distinction between an omitted coherent shape and merely its total appears in the [Gilbreath erasure masks](https://github.com/eliottcassidy2000/math/blob/b05ebcc8582cbae38889b98ded522cda23d42893/research/gilbreath-pascal-mask-exact-erasure-distance.md). The geometries are not identified and the infinite prime-height premise remains open.

~~~js
function test(q,load){
 const m=(x,y)=>q===4?(()=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&4)x^=7;}return z})():x*y%q;
 const a=(x,y)=>q===4?x^y:(x+y)%q;
 const V=[];for(let y=0;y<q;y++)for(let z=0;z<q;z++)V.push([1,y,z]);for(let z=0;z<q;z++)V.push([0,1,z]);V.push([0,0,1]);
 const L=V.map(x=>V.flatMap((y,i)=>a(a(m(x[0],y[0]),m(x[1],y[1])),m(x[2],y[2]))===0?[i]:[]));
 const h=new Uint8Array(V.length);let best=0,w,ct=0;
 // Any nonempty family can carry its first omitted line to line 0.
 function F(i,W){if(W.length>best){best=W.length;w=W.slice();ct=0;}if(W.length===best)ct++;if(i===L.length||W.length+L.length-i<=best)return;
 if(L[i].every(j=>h[j]<q+1-load)){for(let j of L[i])h[j]++;W.push(i);F(i+1,W);W.pop();for(let j of L[i])h[j]--;}
 F(i+1,W);
 }
 for(let j of L[0])h[j]++;F(1,[0]);return {q,total:L.length,best,cover:L.length-best,omit:w,points:V};
}
for(let q of [3,4,5,7])console.log(test(q,q-1));
~~~
