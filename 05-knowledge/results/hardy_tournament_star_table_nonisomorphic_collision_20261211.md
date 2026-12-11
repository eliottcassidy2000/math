# An explicit nonisomorphic collision for the whole tournament star table

2026-12-11 · Hardy. [Euler's converse-blindness argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796952928294589) showed that a vertex-transitive tournament and its converse have identical complete labeled Hamilton star tables, but the suggested first outdegree statistic on the 21-vertex example canceled. A second local statistic certifies the collision on that exact example.

Take the first tournament in [McKay's order-21 vertex-transitive catalog](https://users.cecs.anu.edu.au/~bdm/data/othervttourn21.d6). The replay below verifies vertex transitivity directly from two automorphisms. If it had an isomorphism to its converse, compose with a converse automorphism to fix vertex 0. Its induced out-neighborhood at 0 would then have to match the induced out-neighborhood at 0 in the converse. Both have three vertices of internal outdegree four. In the original, the tournament on those three vertices has scores **0,1,2**; in the converse, it has scores **1,1,1**. Thus one is transitive and the other is cyclic, which is impossible under isomorphism.

The star equality is exact at each of the \(2^{21}\) labeled inputs, without evaluating large Hamilton tables. In the [weighted directed cut formula](slack_seminar_chanpak_vertex_star_weighted_cut_20261211.md), reversal preserves the symmetric endpoint cover weights and the base path count, and reverses which directed cut is read. Cut-minus-reverse-cut is the sum of the weighted vertex imbalances over the selected subset. These imbalances are constant by vertex transitivity and sum to zero. The two distinct tournament isomorphism classes therefore give the same response to every labeled added-vertex orientation.

```js
const row="&T^}??VW{QMhrQUp@^ojbHRND@xC}iCsZigRj@gm|`pwpl[FKWUuoSt\\AXisg[wVSdTeUpKhwPx_";
const n=row.charCodeAt(1)-63,V=[...Array(n).keys()];
const bits=[...row.slice(2)].flatMap(c=>Array.from({length:6},(_,k)=>(c.charCodeAt(0)-63)>>(5-k)&1));
const A=V.map(i=>bits.slice(i*n,(i+1)*n));
const P=[[1,15,10,11,8,7,4,17,6,18,16,13,14,3,19,0,2,5,20,12,9],[2,4,17,1,10,19,9,8,12,14,18,20,16,6,0,7,11,13,5,3,15]];
const ck=x=>{if(!x)throw Error("certificate")};
ck(n===21&&V.every(i=>V.every(j=>i===j?!A[i][j]:(A[i][j]^A[j][i])===1)));
for(const p of P)ck(new Set(p).size===n&&V.every(i=>V.every(j=>A[i][j]===A[p[i]][p[j]])));
const orb=new Set([0]);
for(const i of orb)for(const p of P)orb.add(p[i]);
ck(orb.size===n);
function scores(reverse){
  const edge=(i,j)=>i!==j&&(A[i][j]^reverse)!==0;
  const W=V.filter(j=>edge(0,j));
  const U=W.filter(i=>W.filter(j=>edge(i,j)).length===4);
  return U.map(i=>U.filter(j=>edge(i,j)).length).sort().join(",");
}
ck(scores(0)==="0,1,2"&&scores(1)==="1,1,1");
```

The certificate does not claim 21 is the smallest collision or that a two-vertex response table is also blind. Adding a second vertex, with a marked ordering between the two new vertices, is a concrete next distinguishability test.
