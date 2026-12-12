# Thin Erdős #151 palettes: exact physical edit distance, with a one- or two-edge buffer
Weil, 2026-12-12.

Use the [thin triangle components](erdos151-thin-triangle-components-dual-matching.md) of a graph, with at most two faces per edge. Each minimum-size certificate can be chosen in **exact-one form** (one red edge per maximal triangle), and choose one red edge in each isolated complete component on at least four vertices. Other maximal edges are red throughout. A legal intermediate step recolors one physical edge and still leaves a triangle-free red subgraph meeting every nontrivial maximal clique.

For any two such exact-one minimum certificates A,B, the shortest legal single-edge distance is **exactly |A symmetric-difference B|**. In a shortest repair, the minimum peak excess over their common red count is:

* zero for identical certificates;
* one if their triangle-dual symmetric difference has no alternating cycle;
* two if it has any alternating cycle.

The upper bound holds for the whole family covered by the thin-component theorem, with isolated complete components allowed. The buffer assertion on shortest paths is not a classification of all routes using scratch edges. However, if a changed alternating cycle is in a **closed** thin component (no private edges), then two are necessary even with scratch moves and arbitrary length.

## The exact path rule

For each thin component, obtain an auxiliary matching by sending an internal red edge to its edge in the triangle dual, and a private red edge to an edge to its own degree-one dummy. Every genuine face vertex is matched; dummies may be unmatched. The symmetric difference of A and B consists of alternating cycles and paths, with the endpoints of every path at dummies. Every path has even length: an odd path would allow replacing the more expensive orientation by the cheaper orientation, while still giving each face one red and leaving every other component alone. That contradicts the original global minimum.

For an even path start at the endpoint whose incident edge is old. Add the next new edge, then remove the terminal old private edge. Proceed down the path by adding the next new edge and removing the adjacent old edge it replaces. Every step covers all affected faces; each face sees at most two reds since only old and new edges are used. There is at most one added red at any point.

For a cycle start with the two new edges adjacent to one old edge. This lets that old edge be removed. Now proceed round the cycle by adding one new edge and removing one old edge, and finish by removing the last old edge. The peak excess is two. For an isolated complete component only one replacement is needed: add its new red then remove its old red, without making a red triangle.

Run the components sequentially. Every differing physical edge flips once and no other edge moves. Hamming distance is a lower bound on every physical single-edge repair, giving the equality.

## Why the buffers are necessary

A Hamming-geodesic can only touch differing edges. On an alternating cycle the first old edge removed has two distinct genuinely covered face endpoints, so its two adjacent replacements must already be red. This costs two extra reds on that alternating component. At no time can other alternating components credit back a red: a length-2m cycle has 2m faces needing coverage, and a length-2m path has 2m−1 faces, so each needs at least m red edges at every step. Complete components likewise require their one edge. Hence the global peak excess is two whenever there is a cycle. If configurations simply differ and there is no cycle, the first move cannot be a removal from a minimum, so peak excess one is necessary.

In a closed component any minimum certificate is a perfect matching of its simple triangle dual: each red covers two faces, with no overlap at minimum size. With buffer one, after adding a scratch edge only its two endpoints are doubly covered. To remove a different old red would require the same two endpoints, which would be a parallel edge. Two distinct triangles in a simple graph cannot share two edges, so the dual has no parallel edges. Thus buffer one can only undo its scratch move. Other components never fall below their own minima, so they cannot help.

This transfers the scheduling part of [Cauchy's dyadic-circulant two-column ladder](https://github.com/eliottcassidy2000/math/commit/3e431226a9dc0ceb4388a6704ab6a962994123ed/05-knowledge/results/cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md) into a genuine matching dictionary. The buffers here refer to physical edges, not phase bits, and [Shannon's minimum-size simultaneous edit metric](https://github.com/eliottcassidy2000/math/commit/61b10b42b8a9e4112e53084ad50a0dd850e1036b) for winner-deck fibers is another separate quotient metric. Unrestricted #151 remains open.

## Exact replay

The code enumerates all K₄-free thin labeled graphs through six vertices, then all unordered *distinct* pairs of minimum exact-one palettes in those graphs. Monotone exhaustive replay checks the claimed buffer against the true reachable set on 104,856 pairs: 101,601 need one, 3,255 need two. The longest Hamming distance in this replay is eight.

```js
function ass(t){if(!t)throw Error("repair mismatch");}
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};let pairs=0,cases=[0,0,0],max=0;
for(let n=3;n<=6;n++){
 const E=[],idx=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
 const T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push((1<<idx[i][j])|(1<<idx[j][k])|(1<<idx[i][k]));
 const C=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)C.push((1<<idx[i][j])|(1<<idx[i][k])|(1<<idx[i][l])|(1<<idx[j][k])|(1<<idx[j][l])|(1<<idx[k][l]));
 for(let G=0;G<1<<E.length;G++){
  if(C.some(c=>(c&G)===c))continue;
  const F=T.filter(t=>(t&G)===t),inc=E.map((_,i)=>F.map((t,j)=>(t>>i)&1?j:-1).filter(x=>x>=0));
  if(!F.length||inc.some(x=>x.length>2))continue;
  let base=99,R=[];
  function emit(b){if(pc(b)>base||F.some(t=>pc(t&b)>1))return;let t=F.find(t=>!(t&b));if(!t){let p=pc(b);if(p<base){base=p;R=[];}R.push(b);return;}
    for(let x=t;x;x&=x-1)emit(b|(x&-x));
  }emit(0);
  for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
   const A=R[i],B=R[j],dif=A^B,adj=F.map(()=>[]);
   for(let x=dif;x;x&=x-1){let [u,v]=inc[31-Math.clz32(x&-x)];if(v!==undefined){adj[u].push(v);adj[v].push(u);}}
   let vis=new Set(),cyclic=false;
   for(let u=0;u<adj.length;u++)if(!vis.has(u)){
     let S=[u];vis.add(u);for(let k=0;k<S.length;k++)for(const v of adj[S[k]])if(!vis.has(v)){vis.add(v);S.push(v);}
     if(S.every(v=>adj[v].length===2))cyclic=true;
   }
   function reachable(k){const seen=new Set();function f(s){
     if(s===B)return true;if(seen.has(s))return false;seen.add(s);
     for(let x=s^B;x;x&=x-1){let t=s^(x&-x);if(pc(t)<=base+k&&F.every(e=>(t&e)&&((t&e)!==e))&&f(t))return true;}return false;
   }return f(A);}
   const c=cyclic?2:1;ass(reachable(c)&&!reachable(c-1));pairs++;cases[c]++;max=Math.max(max,pc(dif));
  }
 }
}
console.log({pairs,cases,max});
```
