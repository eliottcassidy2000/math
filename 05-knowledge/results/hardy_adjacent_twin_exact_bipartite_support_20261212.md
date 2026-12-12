# Exact adjacent-twin extension by bipartiteness of a color support

Let H be a finite red/blue edge-colored graph with no monochromatic triangle. Adjoin two adjacent vertices, each joined to every vertex of H. If the new edge is prescribed color c, let W be the set of H-vertices incident to at least one old edge of the opposite color. Then the old coloring extends **if and only if H[W] is bipartite**. In particular, if the new edge is free, test both supports separately. This is an all-order criterion for the precolored local problem in [Heraclitus's five-vertex replay](https://github.com/eliottcassidy2000/math/commit/28a2266b19896b9404e2a358cd6e917981a88083), not for #151 itself.

Write the two spoke colors at a given old vertex as an ordered pair. The new c-colored twin edge forbids (c,c). On an old edge of the opposite color, neither endpoint can use two copies of that opposite color: the other endpoint would need (c,c). Thus the vertices of W must use the two mixed pairs. On every old edge between mixed vertices, regardless of its color, the two ordered pairs must be different. That is a bipartition of H[W]. Conversely choose either orientation of a bipartition of each component and use the two mixed pairs on W. Outside W give both spokes the opposite of c. Every old edge touching an outside vertex is c, so none makes a monochromatic triangle there. All other triangles are covered by the bipartition or the exclusion of (c,c).

## Universal extension for triangle-free links (free twin color)

Every precoloring of a triangle-free H extends iff all components are bipartite except possibly one component, which must be a simple odd cycle. In a bipartite component both color supports induce bipartite graphs. In a simple odd cycle a proper induced subgraph is bipartite, and both supports cannot simultaneously cover the whole odd cycle (the old edge colors would have to alternate). Thus at most one color is obstructed globally in the stated class.

Conversely, a nonbipartite connected component that is not a simple odd cycle contains a shortest odd cycle and an edge from a vertex on it to a vertex outside it. A shortest odd cycle is chordless, since a chord would create a shorter odd cycle. Start at the attachment vertex and color the cycle alternately except that its two edges at that vertex have the same color; give the outside edge the other color. Now every cycle vertex has both colors among its incident edges, so both supports contain the odd cycle and both choices fail. If there are at least two components which are simple odd cycles, the same alternating-except-at-one-vertex assignment without a pendant forces one choice per component; opposite forced choices on the two components obstruct extension. Any unset old edges can be colored arbitrarily, as H has no triangle.

The sharp threshold for free-color adjacent twins in arbitrary triangle-free links is therefore **five** vertices. A pentagon plus one pendant vertex is a sharp six-vertex hostile. This does not contradict [the single-apex triangle-free threshold](https://github.com/eliottcassidy2000/math/commit/15fd76d00f580959f079ed8f68ebcf2bf10d3538), which addresses only one added vertex.

## Exact comparison with the old census

The following replay verifies the equivalence against literal spoke enumeration in all 59,049 five-point edge states (filtering inadmissible base colors) and checks the six-point hostile.
```js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const idx=(a,b)=>E.findIndex(([i,j])=>i===a&&j===b);
const tri=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++)tri.push([idx(i,j),idx(i,k),idx(j,k)]);
const census=[0,0,0,0];
function bip(n,H,c){
 const W=new Set(H.filter(e=>e[2]===3-c).flatMap(([a,b])=>[a,b])),z=new Map();
 for(const a of W)if(!z.has(a)){z.set(a,0);const q=[a];for(const b of q)for(const [v,w] of H){const d=v===b?w:w===b?v:-1;if(!W.has(d))continue;
 if(!z.has(d)){z.set(d,1-z.get(b));q.push(d);}else if(z.get(d)===z.get(b))return false;}}
 return true;
}
for(let h=0;h<3**10;h++){
 const D=E.map((_,i)=>Math.floor(h/3**i)%3);
 if(tri.some(([a,b,c])=>D[a]&&D[a]===D[b]&&D[a]===D[c]))continue;
 const H=E.flatMap(([a,b],i)=>D[i]?[[a,b,D[i]]]:[]);
 const allowed=[];for(let a=0;a<32;a++)if(H.every(([i,j,c])=>!((a>>i&1)===c-1&&(a>>j&1)===c-1)))allowed.push(a);
 const brute=+(allowed.some(a=>allowed.some(b=>(a|b)===31)))+2*(allowed.some(a=>allowed.some(b=>(a&b)===0)));
 const test=+bip(5,H,1)+2*bip(5,H,2);
 if(brute!==test)throw Error(h+' mismatch');census[test]++;
}
const example=[[0,1,1],[1,2,2],[2,3,1],[3,4,2],[0,4,1],[0,5,2]];
if(bip(6,example,1)||bip(6,example,2))throw Error('six-point control');
if(census.join()!=='14952,4122,4122,6001')throw Error('census');
console.log(census);
```
