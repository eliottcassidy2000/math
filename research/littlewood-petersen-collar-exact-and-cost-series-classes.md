# What the Petersen 4/3 hides: a wired series-class rank for exact shortest lifts

The [all-depth result](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md) prices the best **linear** rule against a different optimum at each input. Its 4/3 is a single factor for the entire depth, not multiplied every round. The [matching/collar calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/0349dfd3c70bcc3ac65b9678ebd0d0a4ecfdaf8cb87339626/research/petersen-perfect-matching-collar-matrix-stretch.md) explains the serial update, and the [quadratic calculation](https://github.com/eliottcassidy2000/math/blob/0e4b527503456064516f7082cd86408425943ef1/research/ramanujan-petersen-shortest-lifts-nine-quadratic-collar-channels.md) finds nine channels for Petersen. Here is a general combinatorial formula for the exact number, including arbitrary XOR–AND circuits rather than only one prescribed layer.

## The general price

Let G be a finite undirected graph with degrees two or three, with named alternating-port ring expansion as in the [recursive register](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md). Use simple graphs for the examples; the proof also allows parallel edges but no loops. Input words are its binary cycle space Z. Ignore bridges and put two remaining edges in the same **series class** if their coordinate evaluations on Z are identical. For each class S form the binary vertex column ∂1_S, whose entries indicate odd incidence in that whole class. Then at **every positive depth** the minimum number of scalar AND gates to realize a pointwise-shortest lift (XORs, constants and copying free) is
```
rank_F2 [ ∂1_S : S a nonbridge series class ].
```
In particular it is |V|−1 for a cubic 3-edge-connected graph, and zero for the degree-two Moore pentagon. Degrees and girth do not suffice: the two cubic twenty-vertex girth-five fixtures below need 18 and 19 gates. This is about optimal writes for the marked input, not the optimal stretch of the linear-only problem on arbitrary graphs.

### Why the rank is graph-theoretic

At a cubic vertex the named bridge bits are (a,b,a+b). The shortest rule sets the ring-offset bit to a OR b, which differs from q_v=ab by a linear term. The three possible nonzero pairs are sent to the three distinct two-edge arcs. Their XOR is the full six-edge ring, despite the input patterns summing to zero. At degree two fix either of the equally short arcs once, linearly. Polarizing q_v at x,y∈Z gives ∂(x⊙y) at v, where ⊙ means edgewise product: the local dot product of (a,b,a+b) and (c,d,c+d) is ad+bc. At degree two the same local dot product is zero. Hence the rank of the quadratic outputs modulo affine functions is the rank of the span of ∂(x⊙y).

Every x⊙y is constant on each series class and zero on bridges. Conversely, to isolate the class of a nonbridge edge e=st, look at paths from s to t in G−e. Their unavoidable edges are exactly the other edges in that class. Indeed a cycle containing e is e plus one such path. If every path uses f, every cycle word using e must use f (decompose into simple cycles). If another cycle word used f but not e, adding it to a cycle using both would contradict this implication. The converse is immediate. Give unavoidable edges capacity 2 and the others capacity 1. Every s–t cut has capacity at least 2: a cut of capacity 1 would consist of a single unavoidable edge assigned the wrong capacity. Two integral paths therefore exist by max-flow. Their intersection is precisely the unavoidable set, since other edges have capacity 1. Adding e to both paths gives cycle words whose edgewise intersection is exactly the specified class. This proves the formula for the polarization rank and replaces an exhaustive cut or port census by an incidence matrix.

### Why no more ANDs are needed at deeper collars

An exact first-level output determines each q_v up to affine terms. Even in an arbitrary multi-layer XOR–AND circuit, each final output is in the linear span of the input bits, the constant and the individual gate-output functions. Modulo affine functions, k AND gates span at most k dimensions. This gives the lower bound; collapsing any pointwise-shortest fine lift gives a shortest first-level lift by the exact factor-three weight lower bound at each round.

For the first level, choose a basis from the local products q_v modulo affine functions and compute only those products. One gets all short arcs with rank-many gates. A short arc **never** uses the inactive third port; at each newly created cubic port, the only actual nonzero patterns use its distinguished external bridge and exactly one ring edge. Use a linear rule which is short on those two patterns and long on the unused third pattern. It is exact on all states that reach the port. Repeating this rule and the fixed degree-two rule reproduces the exact factor three at every subsequent level using just XORs. This is a different persistence mechanism from the persistent *linear* charge in the 4/3 schedule: compute the nonlinear switch once, then the prohibited pair never appears.

## Matrix, tilings, and the reciprocal 3/4

The [two-tiling dictionary](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md) separates the two off-diagonal triangles and the diagonal of a binary matrix. Here is a literal use of all three slots. Let u,v be the marked local input vectors on the cubic ports, and let P be a fixed-point-free permutation of their addresses. Both input matrices D_u P and P⁻¹ D_v have *zero diagonal*, so can be encoded by marked two-tiling pairs alone. Their ordinary GF(2) product is D_(u⊙v). Now the entire nonlinear output has moved to the **diagonal**. Discarding the diagonal after multiplication would report the zero matrix for all inputs. The [older intrinsic tournament frame](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) can retain those middle addresses; a bare complement line or independent unmarking cannot substitute for them. The [older reflected collar](https://github.com/eliottcassidy2000/math/blob/ea9e7ef4d665227943b6ca808839e3518db8c7c5/05-knowledge/results/chanpak_free_seam_second_move_20261117/collars/collar.py) similarly keeps left and right incidences before contracting a seam.

The [9/4 matrix-multiplication argument](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex) and the archive's [sharp growth profile](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md) use 4/3 as a **diagonal growth exponent** from concavity and shifted tripling, with reciprocal 3/4 entering the bound. The Petersen 4/3 is a **metric distortion**, 4/3 times a length optimum, and the present rank counts a particular set of binary diagonal products. One can compare keeping a middle address before composition; one cannot substitute these scalar products into the tensor argument or infer a general multiplication bound.

## Replay: same degree and girth, different price

The two twenty-vertex examples are the two-edge join of two Petersen copies and the usual generalized Petersen G(10,2) chart. The script computes the series-class incidence rank and independently computes the rank of all polarized products on a cycle basis. It also checks girth. These comparisons do not require any degree-57 Moore graph.

```js
function rank(xs){const B={};for(let a of xs)while(a){const j=31-Math.clz32(a);if(B[j])a^=B[j];else{B[j]=a;break;}}return Object.keys(B).length;}
function check(n,E){
 const P=Array.from({length:n},()=>[]);E.forEach(([a,b],i)=>{P[a].push([b,i]);P[b].push([a,i]);});
 const seen=Array(n).fill(null),queue=[0],T=new Set();seen[0]=0;
 for(let j=0;j<queue.length;j++){const v=queue[j];for(const [w,e] of P[v])if(seen[w]===null){seen[w]=seen[v]^(1<<e);T.add(e);queue.push(w);}}
 if(queue.length!==n)throw Error('connected');
 const cyc=E.flatMap(([a,b],e)=>T.has(e)?[]:[seen[a]^seen[b]^(1<<e)]);
 const col=new Map();E.forEach(([a,b],e)=>{
  const key=cyc.reduce((x,w,i)=>x|((w>>e&1)<<i),0);
  if(key)col.set(key,(col.get(key)??0)^(1<<a)^(1<<b));
 });
 function polar(x,y){const z=x&y;return E.reduce((m,[a,b],i)=>z>>i&1?m^(1<<a)^(1<<b):m,0);}
 const ranks=[rank([...col.values()]),rank(cyc.flatMap(x=>cyc.map(y=>polar(x,y))))];
 if(ranks[0]!==ranks[1])throw Error(ranks);
 let girth=Infinity;
 for(let o=0;o<n;o++){const ds=Array(n).fill(-1),pr=Array(n).fill(-1),Q=[o];ds[o]=0;
  for(let i=0;i<Q.length;i++){const v=Q[i];for(const [w] of P[v])if(ds[w]<0){ds[w]=ds[v]+1;pr[w]=v;Q.push(w);}
    else if(pr[v]!==w&&pr[w]!==v)girth=Math.min(girth,ds[v]+ds[w]+1);}
 }
 return {rank:ranks[0],girth,classes:col.size};
}
const B=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)B.push((1<<a)|(1<<b));
const P=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(B[i]&B[j]))P.push([i,j]);
const [[u,v],...X]=P;
const J=[...X,...X.map(([a,b])=>[a+10,b+10]),[u,u+10],[v,v+10]];
const D=[];for(let i=0;i<10;i++)D.push([i,(i+1)%10],[i,10+i],[10+i,10+(i+2)%10]);
const S=[check(5,[[0,1],[1,2],[2,3],[3,4],[4,0]]),check(10,P),check(20,J),check(20,D)];
if(JSON.stringify(S.map(x=>[x.rank,x.girth]))!=='[[0,5],[9,5],[18,5],[19,5]]')throw Error(S);
console.log(S);
```
