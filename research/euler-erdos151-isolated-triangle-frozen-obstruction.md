# Degree-nine Erdős 151: three-star fixed-color obstruction for an isolated high triangle

This is a finite obstruction to arbitrary-precoloring extension, **not** a counterexample to a selector coloring or to Erdős #151. It respects maximum degree nine, K₄-freeness, and page cap four. Each of the three removed vertex links is hostile and its degree-four-induced nonisolated subgraph is one edge: the triangle is isolated in the four-page triangle complex. Thus it applies precisely after the [wheel and octahedron removals](https://github.com/eliottcassidy2000/math/commit/77364a6b4a68e8b7c199bd67fd64658eab417a52).

Exterior vertex sets 0–2, 3–5, 6–8 are the three ordered shared-port triples, on ab, ac, bc respectively. Vertex a also sees 9, b sees 10, c sees 11. The exterior coloring below is valid, but the respective feasible six-bit banks for a,b,c are {20,43}, {29,34}, {12,51}, in low-then-high triple order. Every word in each bank is the bitwise complement of the other. Out of the eight phase triples only two permit all three high edges to be assigned at all; they force 111 and 000 respectively. Thus each forces the removed triangle monochromatic.

The colored exterior contains no monochromatic triangle. Reversing the color of edge 0–4 gives an extendible coloring in the replay; hence the entire fixture is colorable. This points to a fourth movable site or one exterior color that may be repaired globally; merely taking all three stars together is insufficient.

```js
const old=[["1,4",1],["0,4",0],["2,5",1],["5,9",0],["2,3",0],["3,9",1],["1,9",0],["0,9",1],["2,8",1],["0,8",0],["1,7",1],["7,10",0],["1,6",0],["6,10",1],["2,10",0],["0,10",1],["3,6",1],["4,6",0],["5,8",0],["8,11",1],["5,7",1],["7,11",0],["3,11",0],["4,11",1]];
const inner=[[12,13],[12,14],[13,14]], spokes=[];
for(let [i,j,b] of [[12,13,0],[12,14,3],[13,14,6]])for(let k=b;k<b+3;k++)spokes.push([k,i],[k,j]);
for(let v=12;v<15;v++)spokes.push([v-3,v]);
const key=(i,j)=>i<j?i+","+j:j+","+i;
const all=new Set([...old.map(([e])=>e),...inner.concat(spokes).map(([i,j])=>key(i,j))]), tri=[],counts=new Map,deg=Array(15).fill(0);
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(all.has(key(i,j))){
 deg[i]++;deg[j]++;
 for(let k=j+1;k<15;k++)if(all.has(key(i,k))&&all.has(key(j,k))){
  for(let l=k+1;l<15;l++)if([i,j,k].every(v=>all.has(key(v,l))))throw Error("K4");
  const es=[key(i,j),key(i,k),key(j,k)];tri.push(es);
  for(const e of es)counts.set(e,(counts.get(e)??0)+1);
 }
}
if(Math.max(...deg)!==9||Math.max(...counts.values())!==4)throw Error("degree/page cap");
const fixed=new Map(old), cols=spokes.concat(inner).map(([i,j])=>key(i,j)), frozen=tri.filter(t=>t.every(e=>fixed.has(e)));
const mono=t=>t.every(e=>fixed.get(e)===fixed.get(t[0]));
if(frozen.some(mono))throw Error("bad exterior coloring");
function test(){
 for(let s=0;s<1<<cols.length;s++){for(let i=0;i<cols.length;i++)fixed.set(cols[i],s>>i&1);if(!tri.some(mono))return s;}
 return -1;
}
if(test()!==-1)throw Error("unexpected extension");
fixed.set("0,4",1-fixed.get("0,4"));
const answer=test();if(answer<0)throw Error("failed repair");
console.log({edges:all.size,triangles:tri.length,answer});
```
