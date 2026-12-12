# Five physical labels cannot create a positive triangle hole

**Every nonnegative rational Hoffman–Singleton triangle filling with integral demands and at most five active retained physical edges has a nonnegative integer filling.** At that support size, the physical-edge totals are not independent constraints at all: they are rationally and integrally redundant once the two state-margin vectors are fixed and feasibility holds. This applies at arbitrary total mass, and it is distinct from the [four states per parity side theorem](https://github.com/eliottcassidy2000/math/commit/78d8977e735ffda0138d11d740763d8caf3b1439), which constrains state support rather than retained labels. It extends [the three-label result](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633) and covers all five-label compatibility shapes, including dense ones.

## A potential criterion

Fix a retained-edge palette L. Form the bipartite state switch graph G_L using all switches with labels in L. Its edge variables are the triangle multiplicities. Let e_i be the i-th unit coordinate for the palette. If one can put a vector p(v) in Z^|L| at every state so that p(u)+p(v)=e_i on every switch of label i, then the entire vector of label demands in a filling x is
```
sum_i (sum_{switches with label i} x_{uv}) e_i
  = sum_{states v} margin(v) p(v).
```
In particular it is determined by the two state charts, independent of the filling. This criterion can be checked by a single traversal: put zero at a root of each component and propagate along a switch of label i via p(v)=e_i−p(u). Revisits test exactly that all alternating cycle label counts are zero. One may keep vertices with zero margins; nonnegative flow automatically avoids them.

Given a feasible rational filling, solve the two-chart problem as an ordinary bipartite transportation problem on this switch support. An integral feasible flow exists because the state margins are integral (equivalently use integer-capacity max flow). Its label vector is necessarily the original integer demand by the potential identity. No extrapolation from a sampled family of margin values is needed. This also covers every subset of a certified five-label palette by discarding edges and reading only the indicated coordinates.

## Exhaustive finite check

Automorphisms of the physical graph carry matchings and their retained edge labels along. The seven supplied permutations are directly checked on all 175 edges, and their edge action is transitive. Six further verified permutations fix edge 0. Their action breaks the 862,924 four-element palettes containing edge 0 into 718 classes. We do not need to assume these maps generate the full physical stabilizer: the orbits under any verified subgroup suffice for coverage.

Every five-element palette has a four-element subset. A physical automorphism sends one edge of that subset to edge 0, and a word in the verified fixing subgroup moves the resulting four-element palette to one of those 718 representatives. The fifth edge then appears in the replay's list of all single-edge extensions. There are **101,729 distinct palettes tested** after duplicate extensions are removed. These are a covering list, not a count of inequivalent five-sets.

The potential test succeeds on every palette. As a secondary check, the switch graph has cycle rank zero in 97,720 entries, one in 3,987 and two in 22. Even when it has two independent switches of circulation, both conserve every label. Thus any genuine nonnegative cone hole, including [the mass-14 example](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323), needs **at least six active retained edges**, irrespective of total mass. There is no assertion here that six labels suffice for a hole or that the 23 linear balances alone establish nonnegative feasibility.

## The redundancy threshold is sharp

The five-label theorem also applies independently to each connected component of the physical-label compatibility graph. Indeed different components cannot meet at any state: all labels incident to the same matching state are pairwise compatible. Riemann independently obtained [five-label component normality](https://github.com/eliottcassidy2000/math/commit/ca5803c68f1e425a8415428632a18622514998e5), with a different rooted census.

At six labels the **redundancy of label totals** already fails. The state hexagon with matching indices 0, 13, 51, 42, 118, 313 has successive retained labels 174, 39, 172, 168, 120, 66. All six labels are distinct. The two alternating switch matchings give exactly the same margins in the two state charts but different label totals. This is a witness that six is the first number needing a real label constraint, **not** a six-label nonnegative integer hole.

## Replay

Append this block to the [Hadamard pentagon/pentagram construction](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) immediately after R. All covering, propagation and count checks use exact integers.
```js
{
const full=[[0,4,3,2,1,20,24,23,22,21,15,19,18,17,16,10,14,13,12,11,5,9,8,7,6,25,29,28,27,26,30,34,33,32,31,35,39,38,37,36,40,44,43,42,41,45,49,48,47,46],[0,1,26,28,25,49,47,14,38,17,39,37,24,33,7,44,42,9,48,22,34,32,19,43,12,4,2,29,3,27,30,46,21,13,20,35,41,11,8,10,40,36,16,23,15,45,31,6,18,5],[0,1,41,44,4,9,48,16,37,5,32,19,18,28,23,33,7,27,12,11,21,20,38,14,47,30,46,17,13,49,25,36,10,15,39,35,31,8,22,34,40,2,43,42,3,45,26,24,6,29],[0,1,46,49,4,28,18,42,9,8,15,33,24,37,16,10,14,38,6,32,27,22,21,43,12,25,31,20,5,34,35,26,19,11,29,30,41,13,17,44,40,36,7,23,39,45,2,48,47,3],[0,1,26,29,4,15,47,8,7,33,20,42,18,17,38,5,37,13,12,43,10,32,23,22,48,25,2,28,27,3,30,36,21,9,39,40,31,16,14,34,35,46,11,19,49,45,41,6,24,44],[0,1,31,34,4,27,7,6,38,17,15,19,43,21,47,10,48,9,42,11,28,13,37,24,23,25,46,5,20,49,30,2,33,32,3,35,41,22,8,44,45,36,18,12,39,40,26,14,16,29],[1,0,4,3,2,21,20,24,23,22,16,15,19,18,17,11,10,14,13,12,6,5,9,8,7,26,25,29,28,27,31,30,34,33,32,36,35,39,38,37,41,40,44,43,42,46,45,49,48,47]];
const fixed=[[0,1,26,28,25,49,47,14,38,17,39,37,24,33,7,44,42,9,48,22,34,32,19,43,12,4,2,29,3,27,30,46,21,13,20,35,41,11,8,10,40,36,16,23,15,45,31,6,18,5],[0,1,41,44,4,9,48,16,37,5,32,19,18,28,23,33,7,27,12,11,21,20,38,14,47,30,46,17,13,49,25,36,10,15,39,35,31,8,22,34,40,2,43,42,3,45,26,24,6,29],[0,1,46,49,4,28,18,42,9,8,15,33,24,37,16,10,14,38,6,32,27,22,21,43,12,25,31,20,5,34,35,26,19,11,29,30,41,13,17,44,40,36,7,23,39,45,2,48,47,3],[0,1,26,29,4,15,47,8,7,33,20,42,18,17,38,5,37,13,12,43,10,32,23,22,48,25,2,28,27,3,30,36,21,9,39,40,31,16,14,34,35,46,11,19,49,45,41,6,24,44],[0,1,31,34,4,27,7,6,38,17,15,19,43,21,47,10,48,9,42,11,28,13,37,24,23,25,46,5,20,49,30,2,33,32,3,35,41,22,8,44,45,36,18,12,39,40,26,14,16,29],[1,0,4,3,2,21,20,24,23,22,16,15,19,18,17,11,10,14,13,12,6,5,9,8,7,26,25,29,28,27,31,30,34,33,32,36,35,39,38,37,41,40,44,43,42,46,45,49,48,47]];
const index=new Map(E.map((e,i)=>[e.join(","),i]));
function onEdges(p){
 if(new Set(p).size!==50||p.some(i=>i<0||i>=50))throw Error("permutation");
 const g=E.map(([a,b])=>index.get([p[a],p[b]].sort((x,y)=>x-y).join(",")));
 if(g.some(e=>e===undefined))throw Error("not a physical automorphism");
 return g;
}
const G=full.map(onEdges), F=fixed.map(onEdges);
if(F.some(p=>p[0]!==0))throw Error("not a stabilizer generator");
const edgeSeen=new Set([0]), edgeQ=[0];
for(let i of edgeQ)for(let p of G)if(!edgeSeen.has(p[i])){edgeSeen.add(p[i]);edgeQ.push(p[i]);}
if(edgeQ.length!==175)throw Error("not edge transitive");
const pack=q=>q.sort((a,b)=>a-b).reduce((s,i)=>s*256+i,0);
const unpack=x=>[x>>16,(x>>8)&255,x&255];
const marked4=[],done4=new Set();
for(let i=1;i<175;i++)for(let j=i+1;j<175;j++)for(let k=j+1;k<175;k++){
 let x=pack([i,j,k]);if(done4.has(x))continue;
 marked4.push([0,i,j,k]);
 const Q=[x];done4.add(x);
 for(let z of Q)for(let p of F){
   let u=pack(unpack(z).map(v=>p[v]));
   if(!done4.has(u)){done4.add(u);Q.push(u);}
 }
}
if(done4.size!==862924||marked4.length!==718)throw Error("four-label coverage");
const switches=Array.from({length:175},()=>[]);
for(let u=0;u<350;u++)for(let v=u+1;v<350;v++)if(R[u][v]===1){
 const g=S[u].filter(e=>S[v].includes(e));
 if(g.length!==1)throw Error("switch label");
 switches[g[0]].push([u,v]);
}
if(switches.some(t=>t.length!==10))throw Error("switch degree");
const counts=[0,0,0],seen5=new Set();
for(let B of marked4)for(let e=0;e<175;e++)if(!B.includes(e)){
 const L=[...B,e].sort((a,b)=>a-b), key=L.join(",");
 if(seen5.has(key))continue;seen5.add(key);
 const H=Array.from({length:350},()=>[]),p=Array(350);let cc=0,nv=0;
 for(let i=0;i<5;i++)for(let [u,v] of switches[L[i]]){H[u].push([v,i]);H[v].push([u,i]);}
 for(let u=0;u<350;u++)if(!p[u]&&H[u].length){
  p[u]=[0,0,0,0,0];const q=[u];cc++;
  for(let x of q)for(let [y,i] of H[x]){
   const t=p[x].map((u,j)=>Number(i===j)-u);
   if(!p[y]){p[y]=t;q.push(y);}
   else if(t.some((z,j)=>z!==p[y][j]))throw Error("unbalanced circulation "+key);
  }
  nv+=q.length;
 }
 const r=50-nv+cc;
 if(r<0||r>2)throw Error("cycle rank");counts[r]++;
}
const witness=[0,13,51,42,118,313], witnessLabels=[174,39,172,168,120,66];
if(new Set(witness).size!==6||new Set(witnessLabels).size!==6||
   witness.some((u,i)=>!switches[witnessLabels[i]].some(([a,b])=>
     a===Math.min(u,witness[(i+1)%6])&&b===Math.max(u,witness[(i+1)%6]))))
  throw Error("six-label sharp example");
if(seen5.size!==101729||counts.join(",")!=="97720,3987,22")throw Error("five-label census");
}
```
