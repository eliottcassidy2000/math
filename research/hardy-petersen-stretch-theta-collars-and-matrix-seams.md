# Why Petersen's 4/3 survives refinement, and what transfers to binary tilings

[Kaczynski's all-depth result](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md) concerns the recursive **coarse** Petersen ring register. The pointwise shortest write for a named initial word x has weight 3^r |x|. A linear section has worst-case ratio exactly **4/3 at every positive depth**, not (4/3)^r. Its proof keeps one rank-two descendant per original junction, with two named scheduling lists. Neither the fine spherical 300/601 write/read pair nor the arithmetic complexity of matrix multiplication has this numerical bound by analogy.

## The binary matrix and collar statement is literal

At a degree-three ring collar the even port triple is (u,v,u⊕v). The three short arcs have a nonzero sum (the full ring), although the three nonzero even port words sum to zero. Thus a linear rule must pay the long-arc correction on at least one of the three active patterns. Choose the excluded third port as the charge mark. The excess is exactly two edges and occurs on (1,1,0), so its mask is uv. The correction can be written as the marked matrix path
```
(u E12)(v E21) = uv E11  over F₂.
```
Here Eij denotes the elementary matrix. The linear projection u⊕v cannot see the difference between the charged state (1,1) and the empty state (0,0). Likewise strict upper/lower tournament tiles for the result see no correction: it lands on the diagonal E11. A further registered column swap J moves E11 to E12, and the charge is visible again. This is an exact miniature of the [paired tiling, retained diagonal and reflected middle interface](https://github.com/eliottcassidy2000/math/blob/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a/05-knowledge/results/hardy_overlapping_tilings_perpendicular_seams_20261212.md) and [the exact seam budget under multiplication](https://github.com/eliottcassidy2000/math/blob/9ee5fc27a8c9aebfdaad09a2d17977c1333cc4e7/05-knowledge/results/hardy_marked_tiling_tensor_seam_rank_and_smith_20261212.md). The two off-diagonal marks can be placed in the two strict Hamilton-spine charts; the returned diagonal needs its own named seam. Independent relabelings of the charts do not preserve a contraction.

This is also the precise restriction to put on “collar”: the local response depends on the *ordered joint mark*, not on separate summaries. In the [signed 3+1 collar archive](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/seam_3plus1_collatz_temperature_20261205/README.md) two cable strips had to share one orientation bit; giving them separate signs creates a spurious solution. Here the analogous illegal relaxation is to pick the shortest arc independently for all three patterns and then call the result a linear section. The integral identity u+v=(u⊕v)+2uv for bits explains exactly what the carry records. The zero binary table alone does not record that cost.

## A sharp two-junction control: the numerical constant is not set by degree

A degree-two vertex has only one active even pattern, so choosing one shortest arc is linear. Odd cycles (degree-two Moore graphs) therefore have **stretch 1** at every depth, in this expansion model. The [earlier triangle–pentagon archive](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/moore-triangle-petersen-odd-cycle-fault-reading-tariff.md) distinguishes the axes: at diameter two the degree-two Moore example is the pentagon, and Petersen is degree three with the same girth. The new thing here is the rank-two collar at a trivalent vertex, not a change from girth three to five.

For a finer test use a **theta graph**: two branch vertices joined by three internally disjoint paths. Its binary cycle space has three nonzero words, with lengths L₁,L₂,L₃ equal to the pairwise path-length sums. Expand degree d vertices into alternating-port 2d-rings exactly as in [Shannon's model](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md). At every depth r the exact optimal stretch, **even among nonlocal linear sections**, is
```
1 + (2/3) min_(c₁,…,cᵣ) max_i [Σ_(j=1)^r 3^(1−j) c_(j,i) / L_i],
```
where each row c_j is a triple of nonnegative integers with sum two.

**Why this is exact.** The local port map on the two-dimensional source is invertible onto the even triple at each original branch. At any such junction the linear arc choice charges either exactly one pattern or all three. When it charges one, the missing port of that pattern is a rank-two descendant: the three nonzero inputs give distinct nonzero port triples there, and all other descendants have rank at most one. When it charges all three, all three ports retain rank two, so one can still follow a rank-two descendant. Thus through any linear lift one can follow two disjoint surviving chains and lower-bound each round's added weight by one chosen charge on each chain. Other charges cannot save any weight. Conversely choose an arbitrary charge per chain at each round, realize it by the corresponding linear ring rule, and use shortest linear choices on the rank-at-most-one images everywhere else. This has exactly those two charges per round. The three-way allocation has a ternary recursion because each older extra edge is magnified by three at every later stage, whereas that round's individual correction costs two.

The formula gives two exact controls:

* If the three paths have equal length a≥2, the stretch is **1+1/(3a)** at all depths. Charge two different words first and both remaining charges on the third word forever. The first-stage pair forces the lower bound. Hence the degree-three collar loss can tend to zero even while the local rank-two obstruction remains.
* For the simple theta with path lengths **(1,2,5)** the cycle lengths are (3,6,7). The depth-one stretch is **10/9**, but at every depth r≥2 it is **71/63**. At the first round, a charge on the shortest word or two charges on one word are both worse than charging the two longest separately. For an optimum at depth two, in the scaled maximum without the factor 2/3, anything below 4/21 rules out a new charge on the length-six word, or even one on the length-seven word. It would then put both on length three, costing 2/9>4/21. To attain the bound, use charge triples (0,1,1), (1,0,1), (2,0,0), then (0,2,0) forever. The third coordinate is 4/3 divided by 7, while the first and second coordinates stay below that maximum even in the infinite geometric sum. Depth two is therefore a real jump, and later levels do not compound it.

Petersen's flat 4/3 is a global incidence certificate for its named cycles and compatible collars; it is not forced by a cubic local building block alone. The theta control gives an exact way to test a proposed transfer before moving to a larger tournament or matrix chart. A signed or binary quotient must retain both the mark carrying the multiplication and the schedule charging that mark.

## Exact replay

Enumerates the six possible charge triples at each level through depth six. The closed-form bounds above cover every depth.
```js
const out=(()=>{
function run(L,R){
 const D=[[2,0,0],[0,2,0],[0,0,2],[1,1,0],[1,0,1],[0,1,1]], result=[];
 let V=[[0,0,0]], p=1;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let d=1;d<=R;d++){
 V=V.flatMap(x=>D.map(y=>x.map((a,i)=>3*a+y[i])));p*=3;
 let best=null, hit;
 for(const x of V){
  let n=0,j=0;for(let i=0;i<3;i++)if(x[i]*L[j]>n*L[i]){n=x[i];j=i;}
  if(best===null||n*best[1]<best[0]*L[j]){best=[n,L[j]];hit=x;}
 }
 let f=p*best[1]+2*best[0], g=p*best[1], c=gcd(f,g);
 result.push([d,hit,f/c,g/c]);
 }
 return result;
} return [[3,6,7],[4,7,7],[4,4,4],[6,6,6]].map(L=>run(L,6));
})();
if(out[0][0].slice(2).join()!=="10,9"||out[0].slice(1).some(x=>x.slice(2).join()!=="71,63")||out[2].some(x=>x.slice(2).join()!=="7,6"))throw Error("distance replay");
console.log(out);
```
