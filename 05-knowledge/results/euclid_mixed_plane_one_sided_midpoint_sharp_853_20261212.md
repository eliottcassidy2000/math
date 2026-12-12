# The 853-edit midpoint is sharp for one-sided relabelings of the actual thirds graph

[Ramanujan's midpoint](https://github.com/eliottcassidy2000/math/commit/7d99a53ccd54d9c70a86b6d719264abcf08a4d1f) is obtained by fixing one side of each sparse component pointwise and moving vertices on the other. In this entire class of relabelings, **853 is optimal**. The fixed side can be chosen separately in every component. The proof does not assume that the permutation preserves whole 27-point cells, is the same in every component, or even preserves the component sets on moved vertices.

This is not a claim about general two-sided competitors. The unconditional guaranteed radius for the actual graph remains in [842,852].

## Local assignment law

In a component, choose either of its two sides. Consider moving a vertex between different orientation shores a and b on that side. On the fixed side remove the two dense partner shores a^1 and b^1. Compare the two residual neighborhoods on the six remaining cells. For every source vertex the **maximum overlap** over target vertices in the new cell is:

| Old and new orientation bits | Maximum overlap | Graph of all maximizing source-target assignments |
|---|---:|---|
| Equal (different motion triples) | 116 | One perfect matching: every source has a unique target |
| Different | 106 | Nine disjoint complete 3-by-3 bipartite graphs |

This holds on both sides of all 32 components, for all 56 ordered pairs of distinct shores (3,584 instances). The maximizing maps at 116 are literally forced; there is no freedom in the augmenting-path choice. At 106, there are (3!)^9 perfect assignments in one such 27-by-27 test.

## Why no smaller one-sided midpoint exists

Let the two graphs be A and f(A). A vertex v whose shore changes has old shore a and its preimage w has shore b distinct from a. The two dense partner sets share none of the fixed vertices: their labels on fixed vertices are unchanged, and the partners are distinct. There are only 864 nonfixed vertices of each shore, so the common dense count is at most 864.

Both residual neighborhoods of v and w lie on the fixed sides of their respective components, which f fixes pointwise. Thus each dense/residual rescue contributes at most 21, since shore labels of the residual neighbors are unchanged. Common residual neighbors cannot be on either of the two excluded partner shores: one of the residual neighborhoods is zero there. They number at most 116 by the local assignment law if w and v are in the same component, and zero if not. Consequently the number of common neighbors is at most 864+42+116=1,022.

The clean graphs have degree 1,875, so the two rows differ on at least 2(1,875-1,022)=1,706 entries. Any common observation must then be at distance at least 853 per vertex from one of the explanations. Ramanujan gives equality. With an orientation bit change the same bound is 863; with a component change it is 969. At radius 853, every moved vertex whose shore changes must therefore stay in its component, preserve the orientation bit, and use its unique best target. The qualifier on changed shores is important: this proof does not say all vertices moved by f change shore.

## Exact replay (Node.js 18+)

The fixed input reconstructs the actual graph from the root matching/coupling test and its group action in Ramanujan's replay. For each component, this adds a fresh census of the 27-by-27 overlap matrices, including the structure and existence of optimal assignments.

```js
const url="https://raw.githubusercontent.com/eliottcassidy2000/math/7d99a53ccd54d9c70a86b6d719264abcf08a4d1f/05-knowledge/results/ramanujan_mixed_plane_actual_cancellation_midpoint_853_20261212.md";
const r=await fetch(url);if(!r.ok)throw Error(r.status);
const data=(await r.text()).split("```js")[1].split("const pi=")[0];
const code="\nconst Hs=new Map();\nfor(const [i,w] of vv.entries()){\n const k=labelR(w);if(!Hs.has(k))Hs.set(k,Array.from({length:2},()=>Array.from({length:8},()=>[])));\n Hs.get(k)[side(w)][shore(w)].push(i);\n}\nfunction pc(v){v-=((v>>>1)&0x55555555);v=(v&0x33333333)+((v>>>2)&0x33333333);return (((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24}\nconst hist={},degHist={},blockHist={};let configs=0;\nfor(const cells of Hs.values())for(const side of [0,1]){\n const H=cells[side], C=cells[1-side];\n if(H.some(x=>x.length!==27)||C.some(x=>x.length!==27))throw Error(\"cells\");\n const V=H.map(row=>row.map(i=>C.map(q=>q.reduce((m,z,j)=>m|((+R[i].has(z))<<j),0))));\n for(let a=0;a<8;a++)for(let b=0;b<8;b++)if(a!==b){\n  const q=V[a].map(x=>V[b].map(y=>x.reduce((n,m,i)=>i===(a^1)||i===(b^1)?n:n+pc(m&y[i]),0)));\n  const match=a%2===b%2?116:106;\n  if(q.some(r=>Math.max(...r)!==match))throw Error(\"classification\");\n  const H=q.map(r=>r.flatMap((v,j)=>v===match?[j]:[]));\n  for(const row of H){const k=[match,row.length];degHist[k]=(degHist[k]||0)+1;}\n  const paired=Array(27).fill(-1);\n  function aug(i,used){for(const j of H[i])if(!used[j]){used[j]=1;if(paired[j]<0||aug(paired[j],used)){paired[j]=i;return true;}}return false}\n  for(let i=0;i<27;i++)if(!aug(i,new Int8Array(27)))throw Error(\"bottleneck assignment\");\n  const seen=new Set(), t=[];\n  for(let i=0;i<27;i++)if(!seen.has(i)){\n   const xs=[i],ys=new Set();seen.add(i);\n   for(let k=0;k<xs.length;k++)for(const j of H[xs[k]])if(!ys.has(j)){\n    ys.add(j);for(let x=0;x<27;x++)if(!seen.has(x)&&H[x].includes(j)){seen.add(x);xs.push(x);}\n   }\n   t.push([xs.length,ys.size,xs.reduce((n,x)=>n+H[x].length,0)]);\n  }\n  const h=[match,JSON.stringify(t.sort((a,b)=>a[0]-b[0])).replaceAll(\"],[\", \"];[\")].join(\":\");blockHist[h]=(blockHist[h]||0)+1;\n  hist[match]=(hist[match]||0)+1;configs++;\n }\n}\nreturn {configs,hist,degHist,blockHist};\n";
console.log(new Function(data+code)());
```
