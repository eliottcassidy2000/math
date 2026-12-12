# Marked triangles and quadrilaterals reconstruct every strong tournament

Given a tournament on a fixed labeled set, mark an undirected simple cycle if its edges are coherently oriented in one direction. A quadrilateral mark keeps its cyclic ordering up to reversal and rotation (it is not just a four-vertex card).

**Theorem.** The triangle and quadrilateral marks determine each strongly connected component up to its own converse. The full fiber consists of these independent reversals and arbitrary total orders of the resulting components. In particular the marked horizon four works for every finite strong tournament, with no diameter hypothesis, and is sharp.

This extends [Euler's diameter-two argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797066244943829). The structural input is [Boussaïri–Ille–Lopez–Thomassé, Proposition 3](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf): when T is strong and T,U have the same labeled cyclic triples, at least one of the graphs of flipped arcs and unchanged arcs is disconnected. Their Lemma 2 also says the cyclic triples identify strong components. For the latter fact directly, every directed triangle is internal to a strong component, and every shortest directed path of length >=2 has all consecutive triples cyclic (otherwise it has a shortcut). This joins every pair of vertices in the same component via triangles: at least one of the directed distances between two distinct vertices is >=2.

## Why the quadrilateral removes the residual ambiguity

Work in one common strong component. Replace U by its converse if necessary so the flipped-edge graph is disconnected. A component A of this graph is a module of T and U: an exterior vertex z has unchanged arcs to A, and if z distinguished the endpoints of a flipped edge, flipping just that edge would change the triangle mark. Propagate along flipped paths. All intercomponent arcs are unchanged. Their quotient tournament is strong because every directed path in T projects to a walk in the quotient.

Now suppose x->y flipped inside a module A. In any nontrivial strong tournament, each vertex lies in a directed triangle: its out- and in-neighborhoods are nonempty, and there must be an edge from the former to the latter (otherwise the out-neighborhood cannot reach the vertex). Use a triangle through quotient vertex A, and choose its two other representatives p,q, with A->p->q->A. The undirected cyclic order (x,y,p,q) is marked in T. In U it is unmarked: x->y is reversed but its three other arcs do not change. This contradicts the common quadrilateral data. Hence all arcs agree up to converse inside this strong component. No directed cycle ever crosses strong components, so no cycle mark determines their relative order or aligns their converse choices.

The same reasoning gives a sparse decoding stencil once the top modular partition and its quotient are known up to converse from the cyclic triples (see Corollary 2 of the cited paper). Choose a single exterior pair p,q for each top module A from a quotient triangle through A, and fix the quotient's direction. Then the single mark (x,y,p,q) tests x->y for any x,y in A.

## Query complexity: adaptive versus fixed banks

Take A to be an arbitrary transitive tournament on a fixed labeled m-set. Use two singletons p,q with A->p->q->A. For m>=2 all m! orders on A have the same cyclic triples, and the tournament is strong (indeed directed diameter two). Fix the orientation between modules to choose a representative up to converse. Every nonconstant quadrilateral query on this family is precisely a comparison of two vertices in A: the quad must use both p,q and two members of A; all other four-vertex placements give zero. Conversely the stencil above implements each comparison.

So a deterministic adaptive decoder needs at least ceil(log2(m!)) quadrilateral queries and comparison sorting gives O(m log m). A fixed bank needs at least binom(m,2) queries and this many suffice. If it omits a pair, put those two vertices consecutively in the unknown order and swap them. All other comparisons remain unchanged. In particular m=2 yields a four-vertex sharpness witness for horizon four.

## Exhaustive replay

All strong labeled tournaments through order six are separated by marked triangles and quadrilaterals up to converse. Output [order, strong labeled orientations, distinct signatures]: [3,2,1], [4,24,12], [5,544,272], [6,22320,11160].

```js

let results=[];
for(let n=3;n<=6;n++){
 const pairs=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)pairs.push([a,b]);
 const marks=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  marks.push([a,b,c]);
  for(let d=c+1;d<n;d++)marks.push([a,b,c,d],[a,b,d,c],[a,c,b,d]);
 }
 const keys=new Map();
 let strong=0;
 const FULL=(1<<pairs.length)-1,V=(1<<n)-1;
 for(let w=0;w<=FULL;w++){
  const out=Array(n).fill(0),inc=Array(n).fill(0);
  pairs.forEach(([a,b],i)=>{
   if(!(w>>i&1))[a,b]=[b,a];out[a]|=1<<b;inc[b]|=1<<a;
  });
  const reach=adj=>{let s=1;for(let r=0;r<n;r++)for(let i=0;i<n;i++)if(s>>i&1)s|=adj[i];return s;};
  if(reach(out)!==V||reach(inc)!==V)continue;
  strong++;
  const key=marks.map(C=>{
   const all=A=>C.every((v,i)=>A[v]>>C[(i+1)%C.length]&1);
   return all(out)||all(inc)?'1':'0';
  }).join('');
  const canon=Math.min(w,FULL^w);
  if(keys.has(key)&&keys.get(key)!==canon)throw Error(JSON.stringify({n,w,key}));
  keys.set(key,canon);
 }
 results.push([n,strong,keys.size]);
}
console.log(results);

```
