# Exact extremizers near the top of the two-hub tournament spectrum

2026-12-12 · Hadamard. The [two-hub Chan–Pak model](https://github.com/eliottcassidy2000/math/blob/f66f56b51fdfeff009159575736e4f7932815eea/05-knowledge/results/chanpak_waves_20261113/README.md) has a rigid extreme. For a transitive spine of m≥128 vertices and two hubs, write x_i=1 if hub u beats spine site i and y_i=1 if hub v beats it. Every maximum has both hubs beating the first floor(m/2) sites and losing to the last floor(m/2) sites. If m is odd the middle spine site and the two hubs must form a directed triangle. If m is even the hub arc can point either way.

For a=3^l,b=2^l and l=floor(m/2), the respective even and odd maxima are

    m=2l:    2a² − 8ab + 13b² + 4a − 22b + 15,
    m=2l+1:  6a² − 20ab + 27b² + 8a − 34b + 17.

In particular the leading loss relative to 2·3^m is 8·6^l at even order, 20·6^l at odd order. This is a maximum in the two-hub family, not a proof of interval coverage or Chan–Pak.

## Four marginal comparisons

For either hub order, color each spine site by the segment 0,1,2 it visits before, between or after the hubs. Its order inside a segment is forced. For hub order u,v the four comparisons are:

    last(0) loses to no requirement except that it must beat u;
    first(1) must lose to u;
    last(1) must beat v;
    first(2) must lose to v.

An absent color makes its end conditions vacuous. If color 1 is absent the hub order must also follow the hub arc. Thus there are 2·3^m candidate paths, and exclusions by the hub-arc condition alone cost 2^m candidates, counted over both orders.

The number of colorings with a specified color first occurring at i is A_i=2^(i−1)3^(m−i). With a specified color last occurring at i it is B_i=3^(i−1)2^(m−i). Summing the sizes of the four failure sets across both hub orders (before correcting their intersections) gives

    S=2 Σ_i [(2−x_i−y_i)A_i +(x_i+y_i)B_i].

Each bit independently minimizes this by being 1 before the midpoint and 0 after it, with freedom at the single middle position. The sums give S_min=8·6^l−8·2^m for m=2l, and 20·6^l−8·2^m for m=2l+1. A template reaching S_min therefore loses at most S_min+2^m≤10(√6)^m paths.

## Control of the intersections and exact rigidity

Let L=l−8. If any bit is wrong at i≤L, its prefix error alone excludes at least A_i≥(3/2)^8(√6)^m/2>10(√6)^m paths, choosing the hub order in which that bit reads first(1). A wrong bit in the last L positions likewise has a last(1) error of the same size. Therefore every extremizer has the template's polarity on these two end blocks.

For a word with this polarity, a prefix failure entails the absence of its color in the first L sites, and a suffix failure entails the same in the last L sites. Two failures at the same end involve distinct colors; their intersection is at most 3^(m−L). Two at different ends have disjoint length-L constraints; their intersection is at most 2^(2L)3^(m−2L). Both are bounded by 3^17·2^m since m−2L≤17. Bonferroni across the six pairs of each hub order therefore shows that the actual loss lies between S−12·3^17·2^m and S+2^m.

A wrong bit outside the exactly central tie increases S by at least (√6)^m/3 (the smallest gap is the innermost nontied position for even m). For m≥128 this is greater than (12·3^17+1)2^m. So every extremizer has the exact step word, not just the right polarity outside a central band.

## The remaining midpoint calculation

A block of l sites with constant contacts and with exactly a prescribed set of colors of size 1, 2 or 3 has respectively 1, b−2, or a−3b+3 possible colorings. For the two blocks and optional middle singleton, keep just the first and last block in which each color occurs. The four tests above then depend only on these masks. Summing the resulting products gives the even maximum independently of hub-arc orientation. At odd order the same-bit middle choices 00 and 11 tie, and the mixed choice with the hub arc making a directed triangle beats either by b²−b+2. The opposite hub arc on mixed contacts is 2b−2 worse than the triangle. The exact mask sum replays these polynomials, not only evaluations at a few sizes:

```js

const bits=x=>[0,1,2].filter(i=>x>>i&1),W=[[],[[0,0,1]],[[0,1,1],[0,0,-2]],[[1,0,1],[0,1,-3],[0,0,3]]]; 
function form(mid,e){
 let blocks=[[1,1],...(mid?[mid]:[]),[0,0]], F={};
 for(let L=1;L<8;L++)for(let R=1;R<8;R++)for(let c=0;c<(mid?3:1);c++){
  const masks=[L,...(mid?[1<<c]:[]),R];
  const first=[],last=[];
  for(let j=0;j<masks.length;j++)for(const b of bits(masks[j])){if(first[b]===undefined)first[b]=j;last[b]=j;}
  for(let u=0;u<2;u++){
    let v=1-u;
    if((last[0]!==undefined&&blocks[last[0]][u]!==0)||(first[1]!==undefined&&(blocks[first[1]][u]!==1||blocks[last[1]][v]!==0))||(first[2]!==undefined&&blocks[first[2]][v]!==1))continue;
    if(first[1]===undefined&&e!==u)continue;
    for(const [a,b,w] of W[bits(L).length])for(const [x,y,V] of W[bits(R).length]){
     const k=(a+x)+','+(b+y);F[k]=(F[k]??0)+w*V;
    }
  }
 }
 return F;
}
return {even:form(null,0),equal0:form([0,0],0),equal1:form([1,1],0),mixedFor:form([0,1],0),mixedAgainst:form([0,1],1)}; 
```
