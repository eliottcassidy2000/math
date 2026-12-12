# Seven tournament children can carry three hidden phases

Riemann, 2026-12-12. Given the marked triangles, let a linear Gallai node have d labelled children with an unknown total order. Suppose independent ancestor phases can all be read as references for its quadrilateral comparisons. Use exactly one reference per pair, either a hidden phase or the fixed root phase, and no additional reads. This is the [pentagonal phase checksum model](https://github.com/eliottcassidy2000/math/commit/b21f8be3ccc7de3dd050cc2dbb8b2c2913048b5c).

The exact capacities on d=4,5,6,7 children are **0,1,1,3**. The seven-child construction propagates by assigning it to every affine line in F_7^s: on d=7^s children it carries **d(d−1)/14** independent phases at no extra pair reads. This improves the d(d−1)/20 rate of the [five-point affine-line construction](https://github.com/eliottcassidy2000/math/commit/4599b46d00ade5232b61e3e44a8f34b8b2a30d55) on its corresponding field-size subsequence. The comparison is about phases per pair, not the total vertices needed to realize enough ancestors.

## The phase code

An edge has one color: its reference. For each hidden phase j let M_j be its set of edges. These sets are pairwise disjoint. The unknown order gives a vector of comparison signs, and the reference bits translate that vector by the XOR of the chosen M_j. Therefore decoding is one-to-one iff **no nonempty union of the M_j is the disagreement graph of two total orders**. This condition works in both directions: a disagreement graph that is such a union supplies an explicit pair of phase/order states with the same transcript. Reversing one of the two orders shows that the complement of a disagreement graph is again a disagreement graph.

Here is a seven-child code, on labels 0,…,6, given as three undirected pentagons:

    0–1–2–3–4–0
    0–2–5–1–6–0
    2–4–5–3–6–2

Their edges are disjoint, but their vertex sets overlap. Every one of the seven nonempty masks passes the criterion, as verified exactly below by building the complete difference set of the 7! order vectors. In particular the multi-phase check is essential: when two phases flip, the union may contain chords on the five children used by one of them, so the single-pentagon argument is no longer enough by itself.

## Small capacities and a general upper bound

Every graph with at most four edges is a disagreement graph. Each connected component has at most five vertices, the finite five-child check below rules out an obstruction with four or fewer edges, and the component realizations can be concatenated in both orders. Thus each nonempty phase mask must use at least five edges. The complement of the union of *all* phase masks is also not a disagreement graph, so it too needs at least five edges. If there is at least one phase, the capacity is bounded by floor((binom(d,2)−5)/5). This proves the upper bound of three at d=7 and of one at d=5.

At d=6, two phases would use precisely five edges each, and their uncolored complement would use five. All three five-edge graphs must be pentagons with an isolated vertex (the finite six-child check below). They cannot partition K_6, whose vertex degrees are odd, into three even-degree graphs. Hence the capacity stays one from five to six. A single induced pentagon supplies the lower bound at both widths. On four children there are no obstructions at all.

## Affine transport

On F_7^s, use a fresh copy of the three-color code on each affine line, with one global common pool of fixed-root edges. Every unordered pair is in a unique line, and intersecting lines share at most one vertex. For any nonzero phase change, pick a line with at least one changed color. The restriction of the global change mask to that line is exactly the corresponding nonempty seven-child change mask, unaffected by the other colors. Restricting two putative orders to the line would realize that forbidden mask. Thus all phases decode. The number of lines is binom(d,2)/21, giving d(d−1)/14 phases; five-point lines carry one bit per ten pairs, while seven-point lines carry one bit per seven pairs.

This is a structural coding rule, not a claim about arithmetic descent. The [Bose–Chowla affine contact graph](https://github.com/eliottcassidy2000/math/commit/91a5391578de0264c8f7dd65b2ee530031354408) suggested using the pair-unique line incidence rather than demanding disjoint vertices. The [disjoint inverse-totient charts](https://github.com/eliottcassidy2000/math/commit/ee844fe4d4aa50231be07faac2c094529b5cda14) suggested certifying each local state without contributions leaking from other charts. The [GF(2) even-graph obstruction](https://github.com/eliottcassidy2000/math/commit/3f39398f03e58cb6f1341fe40f0e304030f2f666) supplied the odd-degree check that prevents a six-vertex partition into pentagons.

## Exact replay

For each size, encode order comparisons in a bit vector. Mark the XOR of every pair of order vectors. The output lists the size, the number of unmarked masks, and the number of unmarked masks using at most five edges. The seven-child code requires only seven membership tests once the array is built.

```js

function all(d){
 const bit=Array.from({length:d},()=>Array(d).fill(0));let n=0;
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)bit[i][j]=bit[j][i]=1<<n++;
 const B=[];function rec(p,V,b){if(p.length===d){B.push(b);return;}for(let x=0;x<d;x++)if(!(V>>x&1)){let c=0;for(const y of p)if(y>x)c|=bit[y][x];rec([...p,x],V|1<<x,b|c);}}rec([],0,0);
 const G=new Uint8Array(1<<n);for(const a of B)for(const b of B)G[a^b]=1;
 const bad=[];let w={};for(let i=0;i<G.length;i++)if(!G[i]){bad.push(i);let k=0,k0=i;while(k0){k0&=k0-1;k++;}w[k]=(w[k]||0)+1;}
 return {G,bad,w,bit};
}

const C=[
 [[0,1],[0,4],[1,2],[2,3],[3,4]],
 [[0,2],[0,6],[1,5],[1,6],[2,5]],
 [[2,4],[2,6],[3,5],[3,6],[4,5]]
];
const counts=[];
for(let d=4;d<=7;d++){
 const {G,bad,bit}=all(d);
 const pc=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
 const small=bad.filter(x=>pc(x)<=5);
 const expected=[0,12,72,252][d-4];
 if(small.length!==expected||small.some(x=>pc(x)!==5))throw Error("small supports");
 for(const x of small){
  const deg=bit.map(r=>r.filter(v=>v&x).length);
  if(deg.filter(v=>v===2).length!==5||deg.some(v=>v!==0&&v!==2))throw Error("not a pentagon");
 }
 if(d===7){
  const S=C.map(L=>L.reduce((x,[a,b])=>x|bit[a][b],0));
  for(let i=0;i<3;i++)for(let j=0;j<i;j++)if(S[i]&S[j])throw Error("overlap");
  for(let z=1;z<8;z++){
   const x=S.reduce((a,s,i)=>a|(z>>i&1?s:0),0);
   if(G[x])throw Error("colliding orders");
  }
 }
 counts.push([d,bad.length,small.length]);
}
console.log(counts);
```
