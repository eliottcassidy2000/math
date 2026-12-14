# One wrong read: protect the capped tip without moving the trusted block

The [whole-shape result](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) had to move the trusted window to correct one wrong read. The [tip-only result](https://github.com/eliottcassidy2000/math/blob/6a3a91e9b094f1891dda657de59d33596d6a0a69/research/gilbreath_cap14_tip_only_mixed_bit_erasure_20261214.md) can stay on the deepest seven-bit block at depth 44, offset 3: the six opposite-tip pairs, unlike the shape pairs, have enough separation.

| Trusted block (depth, offset, width) | Opposite-tip pairs | Minimum taps, one wrong bit | Minimum taps, one wrong gap | Maximum radius with all taps (bits / gaps) |
|---|---:|---:|---:|---:|
| (44,3,7) | 6 | 4 | 4 | 20 / 13 |
| (45,2,7) | 3 | 3 | 3 | 28 / 19 |

At depth 44 the four taps are `47,48,62,84`, one in each of four different registers. At depth 45 three bit reads work at `15,17,44`; to protect against a corrupted register use `15,44,58` instead. With a corrupt register any combination of its tapped bits can be changed, and the location is not flagged. The sender computes one fixed checksum bit after the corruption and does not use the trusted block to pick the checksum. The receiver uses that bit and the trusted block.

For a lower bound with exactly three taps, all three taps must separate **every** opposite-tip pair: otherwise two radius-one balls intersect directly. At depth 44 only tap 84 meets every pair, so three are impossible in either model. At depth 45 two taps cannot separate radius-one balls at all if there is at least one conflicting pair.

The full-input radius is not given by the minimum distance of the six native pairs. For the old seven-bit block the closest native pair is 72 bit positions apart, which suggests 35 correctable bit errors if one tests only native pairs. In fact radius 21 is impossible: pairs from different trusted-block fibers can have intersecting noise balls, forcing incompatible checksums. The signed test below allows such intersections to chain. A noise-ball overlap imposes equality and an opposite-tip pair imposes inequality. Consistency is sufficient: color the centers, give each received word the unique color of the balls containing it, and send any bit outside the union. In a mixed-tip trusted fiber, equal-tip shapes need not have equal individual checksum values unless the opposition constraints imply it. Fibers with only one tip require no checksum at all.

This is still a capped fixed-suffix result. Neither window remembers a general old gap's action on the left edge, and no implication for the actual prime-2 wall is claimed.

## Exact replay

Append this to [the pinned shape generator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) up to the first `const S=shapes()`.

```js
const assert = x => {if(!x)throw Error("certificate failed");};
const W=shapes()[58], G=W.map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
const V=X[0].map((_,t)=>t);
const next=(a,parity)=>a.slice(1).map((v,i)=>parity?v^a[i]:Math.abs(v-a[i]));
const Y=G.map(g=>{let a=g;while(a.length>1)a=next(a,false);return a[0];});
function collect(d,j,k){
 const F=new Map;
 G.forEach((g,i)=>{
   let a=g.map(x=>x&1);
   for(let z=0;z<d;z++)a=next(a,true);
   const key=a.slice(j,j+k).join("");
   if(!F.has(key))F.set(key,[]);
   F.get(key).push(i);
 });
 return [...F.values()].flatMap(f=>f.flatMap((u,i)=>f.slice(i+1).flatMap(v=>Y[u]===Y[v]?[]:[[u,v]])));
}
function dist(a,b,T,gap){
 const diff=T.filter(t=>X[a][t]!==X[b][t]);
 return gap?new Set(diff.map(t=>Math.floor(t/3))).size:diff.length;
}
function test(E,T,r,gap){
 const vert=[...new Set(E.flat())], adj=Array.from({length:G.length},()=>[]);
 const edge=(a,b,w)=>{adj[a].push([b,w]);adj[b].push([a,w]);};
 for(const [a,b] of E)edge(a,b,1);
 for(let i=0;i<vert.length;i++)for(const b of vert.slice(i+1)){
   const a=vert[i];
   if(dist(a,b,T,gap)<=2*r)edge(a,b,0);
 }
 const col=[];
 for(const a of vert)if(col[a]===undefined){
   col[a]=0;const q=[a];
   for(const u of q)for(const [v,w] of adj[u]){
     const b=col[u]^w;
     if(col[v]===undefined){col[v]=b;q.push(v);}
     else if(col[v]!==b)return false;
   }
 }
 return true;
}
for(const [d,j,k,pairs,bit,gap,bitT,gapT] of [
 [44,3,7,6,20,13,[47,48,62,84],[47,48,62,84]],
 [45,2,7,3,28,19,[15,17,44],[15,44,58]]
]){
 const E=collect(d,j,k);assert(E.length===pairs);
 assert(Math.min(...E.map(([a,b])=>dist(a,b,V,false)))===72);
 if(d===44)assert(V.filter(t=>E.every(([a,b])=>X[a][t]!==X[b][t])).join()==="84");
 assert(test(E,bitT,1,false)&&test(E,gapT,1,true));
 assert(test(E,V,bit,false)&&!test(E,V,bit+1,false));
 assert(test(E,V,gap,true)&&!test(E,V,gap+1,true));
}
console.log("Fixed suffix: exact tap minima and exact full-input corruption radii");
```
