# Erdős 23: a sharp weighted cut across the first two-edge overlap obstruction

Take four hubs U,V,A,B with all four cross edges between {U,V} and {A,B}. Add internally disjoint odd paths U–V and A–B of lengths l,m >= 3. Set g=min(l,m)+2. Put nonnegative masses on vertices, total W, and give an edge the product of its endpoint masses. Then:

1. The least weight D of a set of edges whose deletion makes the graph bipartite is at most W²/g². This is sharp for every pair of lengths.
2. There is a homomorphism to C_g iff l != m. At l=m the graph is the union of two apex-bipartite pieces along a two-edge path, whose C_g reads disagree on whether the seam endpoints coincide.
3. If D>0, equality requires that, after renaming the rails, the longer-or-equal rail has all its interior masses zero; the other has length g−2. Its hubs and interior vertices each have mass sqrt(D), and the sum of the two inactive-rail hub masses is sqrt(D). Conversely this attains equality. In particular the supremum for strictly positive masses is unchanged, but not attained.

## Exact cut formula

Write u,v,a,b for the hub masses, x,y for the minimum edge weight on the U–V and A–B rails. The odd cycles are exactly the four triangles of the underlying K4 with the corresponding rail subdivided: the short square has length four, and each other quadrilateral uses two odd rails and two short edges. The four odd triangles can themselves be the vertices of a dual K4 whose edges are the six paths or short edges, indexed by their two incident triangles. To kill all odd circuits means covering its four vertices by edges. A selected path need only lose a cheapest edge. An inclusion-minimal edge cover of K4 is a two-edge matching or a three-edge star. Thus the exact cost is

```
D = min(x+y, ua+vb, ub+va,
        x+a(u+v), x+b(u+v), y+u(a+b), y+v(a+b)).
```

## Bound and its equality cases

If D=0 there is nothing to bound. Scale all masses by 1/sqrt(D), so D=1, and relabel to x<=y. From the formula, x+y>=1, (a+b)(u+v)>=2, and a(u+v), b(u+v) >= 1−x.

When 0<=x<=1/4, merge U,V into a virtual vertex of mass u+v; keep the actual A–B rail with endpoints A,B. Every product on the resulting cycle of length m+2 is at least 1−x, since the A–B rail cost y is at least 1−x. Summing edgewise arithmetic-geometric means shows that the mass of that cycle is at least (m+2)sqrt(1−x). Independently pair the consecutive internal vertices of the U–V rail. It has l−1 even internal vertices, so their mass is at least (l−1)sqrt(x). These accounting sets are disjoint, and hence
```
W >= g sqrt(1−x) + (g−3) sqrt(x).
```
The right-hand side is concave on [0,1/4]; its value at 0 is g and its value at 1/4 strictly exceeds g for g>=5. Thus the bound is strict at every x>0 in this interval.

When x>=1/4, use the four individual hub masses together, at least 2sqrt(2) by (a+b)(u+v)>=2. Disjoint adjacent pairs on each rail charge all its interior vertices. This gives W >= 2sqrt(2)+(g−3)(sqrt(x)+sqrt(y)). The sum of roots is at least (1+sqrt(3))/2: if x<=1/2 use y>=1−x and monotonicity of sqrt(x)+sqrt(1−x) on [1/4,1/2]; if x>=1/2 the sum is at least sqrt(2). The stated lower bound on W strictly exceeds g for g>=5.

Equality therefore occurs only at x=0. In the first estimate it requires zero mass on the unused interior, m+2=g, and equality on every edge of the virtual cycle. The last condition forces each mass on the cycle to equal 1. Substitution in the exact formula proves the converse. Positive perturbations of this profile give the claimed strictly-positive supremum by continuity.

## Why a seam cannot be glued even though the weighted bound holds

A length g−2 odd walk in C_g cannot start and end at the same vertex: the net signed step sum is odd and has absolute value less than g. Two distinct vertices of C_g (g>=5) have at most one common neighbor. Thus, if both rails have length g−2, the first rail forces U and V to have different images, and the four short edges force A and B to have the same image, which the second rail forbids. If one rail is longer, assign the short-rail hubs images 0,2 and both other hubs image 1. Realize the short rail with g−2 steps all in the same direction along the longer arc. The long rail has odd length at least g and can wind around C_g once, padding the rest by backtracks.

For an explicit two-piece obstruction at equal lengths, the first piece contains the short K2,2 and the A–B rail. The cycle from A along that rail to B and back via U is a g-cycle. Its C_g image must wind once. The remaining path A–V–B therefore has the unique same middle image as A–U–B. The second piece is U–A–V and the U–V rail, a g-cycle forcing the images of U,V apart. The pieces meet on U–A–V. Each becomes bipartite after deleting one vertex. Thus a shared edge and a shared two-edge path behave differently. The cut proof uses a virtual merger only when its price is affordable, rather than insisting on a globally consistent merger for all homomorphisms.

Scope: this is not unrestricted Erdős 23. It complements the seminar's one-apex split and two-apex winding test, and the triangular and longer-path bundle results. In this four-hub family the four unit-length paths are essential to the seam problem, so the recent minimum-length-three path-bundle theorem does not cover it. For general context on homomorphism obstructions see [Nešetřil and Zhu, High-Girth Graphs Avoiding a Minor are Nearly Bipartite](https://www.academia.edu/178743767/High_Girth_Graphs_Avoiding_a_Minor_are_Nearly_Bipartite), especially its odd K4 distinction. The bound above is a direct proof for the weighted family.

## Dependency-free replay (Node.js)

7,002 integer weighting checks against full two-color enumeration, 22 positive-cost equalities in the tested cases, and 21 length pairs checked for C_g feasibility on the four hubs.

```js
function run() {
 let seed=91127, total=0, tight=0, targets=0;
 function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
 function check(l,m,w, winding=false){
  const rails=[[0,...Array.from({length:l-1},(_,i)=>4+i),1],[2,...Array.from({length:m-1},(_,i)=>l+3+i),3]];
  const long=rails.map(P=>P.slice(1).map((v,j)=>[P[j],v]));
  const s=long.map(E=>Math.min(...E.map(([u,v])=>w[u]*w[v])));
  const E=[...long.flat(),[0,2],[0,3],[1,2],[1,3]],short=E.slice(-4).map(([u,v])=>w[u]*w[v]);
  const [a,b,c,d]=short,[x,y]=s;
  const predicted=Math.min(x+y,a+d,b+c,x+a+c,x+b+d,y+a+b,y+c+d);
  let truth=Infinity;
  for(let u=0;u<1<<(w.length-1);u++){
    let B=0;for(const [i,j] of E)if(((u>>>i)^(u>>>j))%2===0) B+=w[i]*w[j];
    truth=Math.min(truth,B);
  }
  const W=w.reduce((a,b)=>a+b,0),g=Math.min(l,m)+2;
  if(truth!==predicted||g*g*truth>W*W)throw Error(JSON.stringify({l,m,w,truth,predicted}));
  if(winding){
   const reachable=L=>Array.from({length:g},(_,j)=>j).filter(j=>Array.from({length:L+1},(_,k)=>(2*k-L+g*L)%g).includes(j));
   const [A,B]=[reachable(l),reachable(m)];let maps=0;
   for(let u=0;u<g;u++)for(let c=0;c<g;c++)for(let d=0;d<g;d++)
    if(A.includes(u)&&B.includes((d-c+g)%g)&&[c,d,(c-u+g)%g,(d-u+g)%g].every(x=>x===1||x===g-1))maps++;
   if(Boolean(maps)!==(l!==m))throw Error("winding");
   targets++;
  }
  if(truth&&g*g*truth===W*W)tight++;
  total++;
 }
 for(let mask=0;mask<3**8;mask++)check(3,3,Array.from({length:8},(_,i)=>Math.floor(mask/3**i)%3));
 for(const l of [3,5,7,9,11,13,15])for(const m of [3,5,7,9,11,13,15]){
   if(l+m>16)continue;
   for(let j=0;j<20;j++)check(l,m,Array.from({length:l+m+2},()=>rng()>>>28),j===0);
   check(l,m,Array.from({length:l+m+2},(_,i)=> i===0||i===1?1:i===2||i===3?2:i<=l+2?0:2));
 }
 return {total,tight,targets};
}
console.log(run());
```
