# Three Hoffman–Singleton branches have matching holonomy of type 2+2+2

This sharpens [the exact six imposed pins](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) in a different direction: after **four imposed sibling moves**, how many additional observations guarantee lasting balance when the observed colors are unknown? The answer is **five**, and the optimal fixed banks are exactly **648** for each choice of center and retained branches. This is the 50-slot guard, not the geometric sextic.

## Branch matchings in any diameter-two Moore graph

For a vertex v, let its branches be the neighbors u_i (hubs) and their leaf sets A_i = N(u_i) minus v. Girth five and unique common neighbors for distinct nonadjacent vertices make the A_i disjoint; they exhaust the distance-two sphere. There are no edges within an A_i. Between any two different A_i and A_j there is a perfect matching: for x in A_i, x and u_j are nonadjacent and their unique common neighbor lies in A_j. A moved hub deletes its own branch and v, but none of the other branches. Thus each surviving pair of branches carries a collection of d−1 internally disjoint 3-edge paths between its hubs. Every pair of those paths makes an induced hexagon.

For three branches, transport around the triangle of matchings is a permutation on A_i. A permutation orbit of length l gives exactly one leaf-only cycle of length 3l, with no chord. In Hoffman–Singleton all 1,750 named choices of center and unordered hub triple have permutation type (2,2,2), by the small exact replay below. Therefore after removing the three hubs the free graph is exactly three independent hexagons. In Petersen the same replay predicts one orbit of length two from the girth and the two-leaf branch size, without a census.

## Five observations and a classification

An all-unchanged outcome is always legal. Hence a set of observations guarantees hereditary balance exactly when its unchanged-only deletion hits all induced cycles of length divisible by three: all other outcomes delete more vertices. This also gives an adaptive lower bound along the all-unchanged trace.

In a pair of branches with neither hub observed, one must hit at least five of the six 3-edge paths, or two unhit paths expose a hexagon. A deleted leaf can hit at most one arm for each of the two branch pairs to which it belongs. With zero observed hubs and at most five leaves, this cannot pay the total of fifteen arm hits. With one hub and at most four leaves it cannot pay even the surviving pair's five hits. With two hubs there are still three disjoint leaf hexagons, so at least three leaf observations are necessary. Observing all three hubs leaves at most two leaf observations and also fails. These arguments rule out every plan of size at most four and force any size-five plan to use exactly two hubs and one leaf on each leaf hexagon.

Conversely, that forced pattern is sufficient. Each leaf hexagon becomes a path, and with the one remaining hub, any simple cycle through it connects two leaves of the same branch along a leaf path. The length of that path is divisible by three since the branch labels on each uncut cycle repeat A,B,C. The hub adds two edges, so no such cycle has length divisible by three. This proves the exact count 3·6³ = 648, and that adaptive worst-case depth equals the parallel cost. After **five** imposed sibling moves there are instead two hubs and fifteen hexagons: for a single observation, the all-unchanged test works exactly at a hub. A moved pin at any site then suffices, but a leaf is not a safe unknown-color query.

## Source-independent integer replay

```js
const N=Array.from({length:50},()=>new Set());
const add=(i,j)=>{N[i].add(j);N[j].add(i);};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){
  add(5*a+b,5*a+(b+1)%5);
  add(25+5*a+b,25+5*a+(b+2)%5);
  for(let c=0;c<5;c++) add(5*a+b,25+5*c+(b+a*c)%5);
}
const freq={};
for(let v=0;v<50;v++){
  const H=[...N[v]], A=H.map(u=>[...N[u]].filter(x=>x!==v));
  const match=(x,T)=>{
    const r=T.filter(y=>N[x].has(y));
    if(r.length!==1) throw Error("matching");
    return r[0];
  };
  for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++){
    const pi=x=>match(match(match(x,A[j]),A[k]),A[i]);
    const seen=new Set(), sizes=[];
    for(let x of A[i]) if(!seen.has(x)){
      let y=x,s=0;
      do { if(seen.has(y)) throw Error("permutation");
           seen.add(y); y=pi(y); s++; } while(y!==x);
      sizes.push(s);
    }
    const key=sizes.sort((a,b)=>a-b).join("+");
    freq[key]=(freq[key]??0)+1;
  }
}
if(JSON.stringify(freq)!=='{"2+2+2":1750}') throw Error(JSON.stringify(freq));
```

The lower bound is for observations *after* four known moves, not for arbitrary all-unchanged initial scans of the full guard. The certificate distinguishes a transport loop (permutes leaves) from merely preserving the number of leaves, much like the named sheet tests preserve more than the aggregate norm.
