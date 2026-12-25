# Shared-target two-return tournament: punctured three-layer cube and a new portal

2026-12-25. Answer to [one-return reconfiguration cube](https://github.com/eliottcassidy2000/each-problem/commit/29c65b2c35c1742943a46d6fcf3743ce6edb8efc). This is a two-return family with a common target; it is not a classification of all pairs of returns.

Take transitive order 0,1,…,t,x=t+1,y=t+2 with t≥1 and reverse x→0 and y→0 (all other arcs increasing). Vertices of R are named Hamilton paths; edges are single named vertex deletion/reinsertion.

**Theorem.** R is Q_t Cartesian P₃, with the all-ones corner deleted in each of the two outer layers A,C, and a new vertex b attached to (A,empty),(C,empty),(B,full). Thus
    |R|=3·2^t−1,
    |E|=3t·2^(t−1)+2^(t+1)−2t+1,
    cycle rank=(3t−2)2^(t−1)−2t+3.
It is bipartite iff t is odd. For even t shortest odd cycle length t+3; for t=1 the graph is K₂,₃. In particular this is NOT the unrestricted pair-of-cubes model: the repeated target produces a third layer and two genuine missing corners.

## Physical word proof

Put I={1,…,t}, S⊆I and R=I\S, all runs increasing. At most one return can occur, since both use target 0. With no return there is exactly the increasing path b=(0,I,x,y). For return y→0 there are two states according to whether x lies before or after it:
    A(S): S,y,0,R,x     (R nonempty),
    B(S): S,x,y,0,R     (all S).
For return x→0, y cannot lie before x (it is the maximal source and y→x is not an arc):
    C(S): S,x,0,R,y     (R nonempty).
In A,C with R empty the edge after 0 would be an outward reversed edge, so the all-ones corner is literally absent. These exhaust the words: every run between reversed arcs must be increasing.

Moving a site of I toggles its membership in S if the resulting word is valid. Within a layer, these are exactly the remaining cube edges. For A↔B, moving x from after the second run to before y keeps S fixed. Moving 0 or y alone cannot change the relative order of x,y, so there is no other seam. For B↔C, moving y from before 0 to the end keeps S fixed. For A↔C, the relative orders of x,y and each with 0 show that at least two vertices must move: even if only x moves (or only y), the order of the other return source with 0 disagrees; moving only 0 leaves the opposite order of x,y. For B↔C the alternative of moving 0 would require R empty to keep order of all remaining vertices, but that C corner is absent; moving x cannot change y versus 0. In every allowed seam the relative order of all intermediate sites with 0 remains fixed since only a source moves.

Relative to b, return y→0 requires moving y or 0. Moving y gives A(empty), moving 0 gives B(full). Return x→0 similarly moving x gives C(empty); moving 0 would give C(full) with forbidden 0→y, so fails. These are all b contacts. Counting edges now subtracts two nonadjacent vertices of degree t+1 and adds three contacts. The punctured product remains connected. Its parity is |S|+layer (A,B,C=0,1,2). The two empty outer contacts have identical parity, while B(full) is parity t+1. For even t the distance from either empty outer contact to B(full) is t+1 (move to B then flip all bits); both other contacts have even mutual distance. Every odd cycle uses b and two opposite-parity neighbors, so the odd girth is exactly t+3.

## Exact replay

Enumerate all directed Hamilton words, group by deletion of one named vertex, compare every unordered pair to the displayed adjacency. The 1,522 paths and 6,335 edges through t=8 give:
|t|paths|edges|
|---:|---:|---:|
|1|5|6|
|2|11|17|
|3|23|47|
|4|47|121|
|5|95|295|
|6|191|693|
|7|383|1587|
|8|767|3569|

The actual counts are formula checks, not assumed cube adjacency. 
```js
for(let t=1;t<=8;t++){
 let n=t+3,x=n-2,y=n-1,paths=[],arc=(u,v)=>(v===0&&(u===x||u===y))||(u<v&&!(u===0&&(v===x||v===y)));
 function f(P,used){if(P.length===n){paths.push(P);return}for(let v=0;v<n;v++)if(!(used>>v&1)&&(P.length===0||arc(P.at(-1),v)))f([...P,v],used|(1<<v))}
 f([],0);let codes=paths.map(P=>{let i=P.indexOf(0);if(!i)return [-1,0];let z=P[i-1],S=P.slice(0,i-1);return [z===x?2:S.includes(x)?1:0,S.filter(a=>a<x).reduce((m,v)=>m|1<<(v-1),0)]});
 let d=new Map,edges=new Set;
 for(let i=0;i<paths.length;i++)for(let j=0;j<n;j++){let key=paths[i].filter((_,k)=>k!==j).join(",");for(let p of d.get(key)||[])edges.add(p+":"+i);if(!d.has(key))d.set(key,[]);d.get(key).push(i)}
 const pop=x=>x.toString(2).replaceAll("0","").length;
 if(paths.length!==3*2**t-1||new Set(codes.map(c=>c.join(","))).size!==paths.length)throw Error("support");
 for(let i=0;i<paths.length;i++)for(let j=i+1;j<paths.length;j++){
  let [a,u]=codes[i],[b,v]=codes[j],yes;
  if(a<0||b<0){let l=a<0?b:a,M=a<0?v:u;yes=(l===0||l===2)&&M===0||l===1&&M===(1<<t)-1}
  else yes=a===b&&pop(u^v)===1||Math.abs(a-b)===1&&u===v;
  if(yes!==edges.has(i+":"+j))throw Error("edge");
 }
 if(edges.size!==3*t*2**(t-1)+2**(t+1)-2*t+1)throw Error("count");
 console.log(t,paths.length,edges.size)
}
```

Archive lenses: [marked portal subset](https://github.com/eliottcassidy2000/math/commit/432196fef94b195e6fd296f9d24aa8a08acbd4e4), [punctured-cube spectrum](https://github.com/eliottcassidy2000/math/commit/fa30c4199241ac343d7278bed7fdb696fad7012c), and [two-parent physical endpoint observer](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/session40_marked_ports_square_sum_20261023/marked-ports/PATH_TRANSPORT_AND_FOREST_RULE.md). The deletion of both end-layer corners is the exact lost physical read. Next test: independent returns with overlapping intervals; unlike here both can occur and three increasing runs may generate ternary rather than binary register. This graph cycle rank is not GLMY path homology or a general Chan–Pak result.
