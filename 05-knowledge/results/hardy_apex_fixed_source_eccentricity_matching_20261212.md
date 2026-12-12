# Fixed-source apex eccentricity is a matching number

[Parmenides's stratified diameter](https://github.com/eliottcassidy2000/abstract-structures/commit/af9b4945f81883f6d9eb769d7d08f248931a8cf2) maximizes over both boards, leaving open the eccentricity from a specified starting board. Fix a labeled near-regular tournament S on 2m vertices and a target high set H' of size m. Let A be the highs of S that remain high, B the lows that remain low, s=|A|=|B|, and q the maximum matching number of the S-arcs A→B. The exact farthest apex-flip distance to that target stratum is
```
binom(2m,2) − 2s + q.
```
In particular the deficiency from the stratified diameter is exactly s−q. This is a fixed-source eccentricity, not the nearest-board role exchange.

**Fewest agreements.** Start by reversing S. Agreement arcs form a directed graph with divergence +1 on A, −1 on B and 0 elsewhere. Conversely any such edge subset of S gives a legal target by keeping exactly those arcs. Decompose into s directed paths and cycles; at most q paths can have length one because their endpoints form a matching. Thus at least 2s−q arcs must agree. To attain it, keep the q matched arcs. There are no forward arcs from any unmatched high to any unmatched low, since the matching is maximal. For each remaining pair h,l, find a relay h→z→l: h has m outneighbors and l has m inneighbors, both in the other 2m−2 vertices, so there are at least two choices. Each relay is outside both unmatched sets, because no unmatched high points to an unmatched low. The length-two paths are therefore edge-disjoint, even if relays are reused; their edges are also disjoint from the matched arcs. This reaches the required margins with exactly 2s−q agreements. The same direct/relay mechanism was [independently used by Euler](https://github.com/eliottcassidy2000/abstract-structures/commit/d3d37e54d716f4ea7a69868b94e44a7dd74e52ae) for the nearest board with prescribed roles; here it operates on the agreements with the full converse as reference.

**The surcharge cannot make another board farther.** By the [pointed flip law](https://github.com/eliottcassidy2000/math/commit/df66816f98bf8535a0fa6d8d726d26f416b1fdf3), distance is at most the number of disagreements plus 2F, where F counts monochromatic nontrivial disagreement components. A locked component has zero divergence, since all its divergences have one sign and sum to zero, so every vertex in it has unchanged role. Each locked vertex agrees on at least m arcs (all comparisons to the opposite shore of S), and each other unchanged vertex agrees on at least one. There are at least 3F locked vertices. Hence the number a of agreements satisfies
```
a − 2F ≥ s + ceil((3m−7)F/2).
```
For F=0 we already have a≥2s−q. For positive F and m≥6, the last ceiling is at least m≥s. For m=4,5, it is at least m−1, which suffices unless s=m, in which case q≥1 (some high-to-low arc always exists). For m=3, a lock requires s=3 and q≥2 because the high-to-low graph has six edges and a bipartite graph on shores of size three with matching number at most one is a star of size at most three. For m≤2 no nonempty monochromatic cyclic component exists. In all cases a−2F≥2s−q, proving the desired upper bound. The target constructed above already has that many disagreements, so attains it.

For the Hall-deficient ten-vertex source in Parmenides's note, at fixed roles s=5 and q=4 (the three exceptional highs see only two lows, and a four-matching exists). Its eccentricity in that stratum is 39 rather than the global diameter 40.

## Exact replay
Breadth-first distances and maximum matchings agree in 52,948 comparisons of one source with an entire prescribed destination stratum, covering every near-regular source through six vertices.
```js
let checks=0;const reps=[];
const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s};
for(const n of [2,4,6]){
 const m=n/2,E=[],directions=[],states=[],by=new Map();
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
 const cap=1<<E.length,flag=new Int16Array(cap);flag.fill(-1);
 for(let x=0;x<cap;x++){
  const d=Array(n).fill(0),adj=Array(n).fill(0);
  E.forEach(([u,v],j)=>{if(!(x>>j&1))[u,v]=[v,u];d[u]++;adj[u]|=1<<v;});
  if(d.every(t=>t===m||t===m-1)){
   const h=d.reduce((a,t,i)=>a|((t===m?1:0)<<i),0);
   flag[x]=h;states.push(x);directions[x]=adj;
   if(!by.has(h))by.set(h,[]);by.get(h).push(x);
  }
 }
 let pairs=0;
 for(const x of states){
  const d=new Int16Array(cap);d.fill(-1);d[x]=0;const Q=[x];
  for(let i=0;i<Q.length;i++){
   const z=Q[i],h=flag[z];for(let j=0;j<E.length;j++){
    let [u,v]=E[j];if(!(z>>j&1))[u,v]=[v,u];
    if((h>>u&1)&&!(h>>v&1)){
     const y=z^(1<<j);if(d[y]<0){d[y]=d[z]+1;Q.push(y);}
    }
   }
  }
  if(Q.length!==states.length)throw Error('disconnected');
  for(const [h,targets] of by){
   const S=flag[x]&h,Z=((1<<n)-1)&~(flag[x]|h);
   const aa=Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1);
   const maxmatch=(i,C)=>{if(i===aa.length)return 0;let best=maxmatch(i+1,C);
    for(let j=0;j<n;j++)if((C>>j&1)&&(directions[x][aa[i]]>>j&1))best=Math.max(best,1+maxmatch(i+1,C^(1<<j)));
    return best;};
   const k=E.length-2*pc(S)+maxmatch(0,Z);
   let max=-1;for(const y of targets)max=Math.max(max,d[y]);
   if(max!==k)throw Error([n,x,h,k,max].join());
   pairs++;checks++;
  }
 }
 reps.push([n,states.length,pairs]);
}
console.log({checks,reps});
```
