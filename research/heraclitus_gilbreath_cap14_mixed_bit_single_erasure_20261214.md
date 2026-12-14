# Cap 14: one retained checksum bit can survive losing a raw bit, but not an endpoint gap

We use Kaczynski's [shortest-block collision census](https://github.com/eliottcassidy2000/math/blob/2633c91692e7df75f81e989e47b62e3f71ca3296/research/gilbreath_cap14_nonlinear_checksum_conflict_graph_20261214.md) and [second-bit noise law](https://github.com/eliottcassidy2000/math/blob/99b7f71cbce27f9cdc609ef428f40f0131ea387c/research/gilbreath_cap14_reflected_degree_and_noisy_tap_distance_20261214.md). The binary Rule 90 block is trusted; the one missing raw bit is identified before computing the checksum. The checksum is fixed for each erasure index and cannot depend on the observed block. The decoder may know the erasure index. A tap now specifies both a gap address and a bit of its half-gap, with no repetitions.

- At 58 labels, for row 44 offset 3 of length 7, the exact cost for tolerating one bit erasure is **six distinct taps**. Tap IDs are `3,4,78,90,165,166`, with ID `3*i+b` meaning bit `b` of half-gap `i` (zero-based). Thus take the low and middle bits at gaps 1 and 55 and the low bits at gaps 26 and 30. The index of the erased tap is free side information, not a retained data bit.
- At 57 labels, for row 44 offset 1 of length 10, **even all three bits of every half-gap cannot survive a single erased bit**: there are collided pairs differing in just tap 1 or just tap 166.
- If the erasure unit is the whole gap register instead of one bit, neither deepest block survives, even with every full gap read. In particular the 58-label repair pays for *two distinct bits in the same gap*. This is not a repair against loss of that register.

## Certificate
For a retained block with fibers of size at most two, let E be the unordered pairs in its doubleton fibers. For a set T of raw bits and a particular erasure e, project both endpoints of each pair onto T without e. Their projected words must get opposite checksum bits. So the projected pair graph must be loopless and bipartite. Checking it is both necessary and sufficient, including all collisions between projected words coming from different fibers. One simply colors its connected components. The conclusion for a whole-gap erasure uses only loops and does not depend on the one-bit budget.

There are 20 collided pairs at 58 labels. Among these are pairs whose entire difference supports are {3,4} and {165,166}, so the four taps in their union are compulsory. The witness above passes the six graph tests. Every set of size at most five is contained in the compulsory four plus one candidate. All 167 remaining single additions fail a graph test. Failure is downward monotone: deleting an additional read cannot fix a loop or an odd-cycle constraint, because a putative coloring on fewer coordinates could be pulled back to the longer words. At 57 labels there are 24 pairs, including the singleton differences listed above. None of these counts needs a prime starting address.

Archive bridge: the [Pascal lane erasure certificate](https://github.com/eliottcassidy2000/math/blob/814c7cb560770ae3d05eab820f8f4e75d575e5b4/research/heraclitus_gilbreath_three_erasure_pascal_radius20_20261214.md) tests a *named* family of erased lanes. Here the same discipline separates an erased bit from an erased gap, and noisy reads from merely identifying a collision pair. The projection graph is the binary matrix dictionary: its incidence constraints are one GF(2) equation per collided pair, while its variables are *distinct projected words*, not sites in the original gap tape. This is a finite capped shape statement, not a Gilbreath wall bound.

## Exact replay

Reuse the shape enumerator `shapes()` (through its closing brace, before `const S=shapes()`) from the [pinned replay](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). Append this JavaScript. No supplied shape list or heuristic search is needed.

```js
const S=shapes(), assert=x=>{if(!x)throw Error("certificate failed")};
for (const [n,k,d,j] of [[57,10,44,1],[58,7,44,3]]) {
  const G=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
  const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
  const F=new Map();
  G.forEach((g,i)=>{
    let r=g.map(x=>x&1);
    for(let t=0;t<d;t++)r=r.slice(1).map((v,p)=>v^r[p]);
    const key=r.slice(j,j+k).join('');
    if(!F.has(key))F.set(key,[]);
    F.get(key).push(i);
  });
  assert([...F.values()].every(r=>r.length<=2));
  const E=[...F.values()].filter(r=>r.length===2);
  const D=E.map(([u,v])=>X[u].flatMap((x,p)=>x===X[v][p]?[]:[p]));
  const one=(t)=>D.some(r=>r.join()===t);
  assert(E.length===(n===57?24:20));
  if(n===57){assert(one('1')&&one('166'));continue;}
  assert(one('3,4')&&one('165,166'));
  function bip(T){
    const edges=new Map(), c=new Map();
    for(const [u,v] of E){
      const a=T.map(p=>X[u][p]).join(''), b=T.map(p=>X[v][p]).join('');
      if(a===b)return false;
      if(!edges.has(a))edges.set(a,[]);
      if(!edges.has(b))edges.set(b,[]);
      edges.get(a).push(b);edges.get(b).push(a);
    }
    for(const a of edges.keys()){
      if(c.has(a))continue;
      c.set(a,0);
      const q=[a];
      for(const u of q)for(const v of edges.get(u)){
        if(!c.has(v)){c.set(v,1-c.get(u));q.push(v);}
        else if(c.get(u)===c.get(v))return false;
      }
    }
    return true;
  }
  const robust=T=>T.every(e=>bip(T.filter(p=>p!==e)));
  const forced=[3,4,165,166]; let trials=0;
  for(let p=0;p<X[0].length;p++)if(!forced.includes(p)){
    assert(!robust([...forced,p])); trials++;
  }
  assert(trials===167);
  assert(robust([3,4,78,90,165,166]));
}
console.log("exact six and singleton obstructions verified");
```
