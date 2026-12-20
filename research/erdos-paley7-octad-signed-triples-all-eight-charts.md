# An octad orientation lifts the hidden symmetries, but not the single-chart arc metric

**Proved with a finite distance census.** The [unsigned torus's hidden eighth label](euclid-paley7-face-code-point-plane-geometry.md) and [elliptic branch-quartet dictionary](weil-paley7-torus-projective-octad-elliptic-branch-type.md) admit a signed refinement on *all* eight anchors. This does not contradict [the arc-metric non-lifting theorem](gauss-paley7-oriented-arc-metric-full-symmetry.md): the old metric fixes an anchor, while the new metric records every anchor at once.

Identify the eight labels with the projective line over F_7. For a point a choose a nonzero two-vector v_a representing it, and define the alternating sign on distinct triples by
```
e(a,b,c) = chi(det(v_a,v_b) det(v_b,v_c) det(v_c,v_a)).
```
Here chi is the quadratic character; each point scaling contributes a square. A projective transformation with matrix G multiplies every triple sign by chi(det G). In the chart anchored at infinity, use v_infty=(1,0) and v_x=(x,1). Then e(infty,x,y)=chi(y−x), precisely the ordinary Paley arrows. The other seven anchors give Paley charts too, after a projective change of coordinates and possibly a global reversal.

An anchored chart determines the entire alternating sign table: on a sorted quartet the product of its four signs is +1, since every determinant occurs twice after putting the arguments of each pair in increasing order, and the four extra minus signs cancel. Equivalently, for distinct a,b,c away from the anchor r, e(a,b,c)=e(r,a,b)e(r,a,c)e(r,b,c). Thus the 240 relabelled signed words restrict bijectively to the 240 oriented Paley boards in *each* chart. More explicitly, the stabilizer of the all-octad signed table contains PSL_2(F_7) of order 168, and restriction already gives at least 240 words (use permutations fixing infinity). Therefore the stabilizer equals PSL_2. The oriented cover maps from S_8/PSL_2(F_7) onto S_8/PGL_2(F_7); a nonsquare determinant exchanges the two signed words in each fiber. This is a literal S_8 action on the oriented *set*, not on the metric of the 21 arrows with one fixed infinity.

## Distance splitting and exact error budget

On 56 unordered triples use a fixed increasing order to write the signs. A relabelling may negate both recorded signs on a triple but preserves their disagreement. Each disagreement contributes to the arc distance in precisely its three anchored charts. Consequently the 56-coordinate distance is one third of the sum of the eight physical arc distances. The full distribution from one word is

| 56-coordinate distance | 0 | 24 | 32 | 56 |
|---:|---:|---:|---:|---:|
| Words | 1 | 119 | 119 | 1 |

A complete observed signed octad therefore uniquely corrects up to 11 wrong triple signs or 23 announced erasures, sharply. This redundancy uses 56 coordinates, not the 21 arcs or the 35 unsigned faces. For example, two boards may disagree in just six arrows at the chosen infinity. The six-cycle move has eight chart distances 6,6,10,10,10,10,10,10. The two-triangle move has 6,6,14,14,14,14,14,14. Both have exactly two anchors at which the edit is physically short, but their all-octad distances are 24 and 32. In the language of the [earlier marked torus clock](erdos-marked-three-five-paley-torus-petersen-topologies.md), the distinguished anchor is a mark that can move; forgetting it while retaining all chart signs is different from discarding the orientations.

## The 120 unoriented tori form a tight frame in dimension 35

Treat a signed word as a vector of length sqrt(56) in the third exterior power of R^8. For every fixed directed pair a,b, the six signs e(a,b,c) sum to zero: the chart anchored at a is a regular tournament. Hence every vector is killed by contraction with the all-ones vector. The kernel is the third exterior power of its seven-dimensional orthogonal complement, of dimension C(7,3)=35.

Choose one unit vector from each of the 120 antipodal pairs. Distances 24 and 32 give inner products +1/7 and −1/7, so the 120 lines are equiangular. If G is their Gram matrix, trace(G)=120 and trace(G²)=120+120·119/49=120²/35. Cauchy–Schwarz on its nonzero eigenvalues forces rank at least 35. The contraction bound gives the reverse inequality, so all its nonzero eigenvalues equal 120/35=24/7. This is an [equiangular tight frame](https://www.cs.utexas.edu/~inderjit/public_papers/equiangular.pdf) with an explicit tournament realization; no novelty claim is made for the frame parameters. In unnormalized sign coordinates, summing the 240 outer products gives 384 times the orthogonal projector onto the 35-dimensional kernel. The two-point coordinate law is therefore exact: distinct triple signs have zero covariance unless their triples share an edge, in which case it is ±1/5 (the sign depends on edge orientation). Indeed the projector is I−(1/8) times exterior multiplication by the all-ones vector followed by contraction with it. Its off-diagonal entries are 0 or ±1/8, and 384/240=8/5.

## Exact replay

This uses the 7! permutations fixing infinity; their 240 distinct sign tables exhaust the full S_8 orbit by the stabilizer argument. It counts all anchor profiles, separated by unsigned face distance and parity of the chart relabelling.

```js
const R=[1,2,4];const triples=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)triples.push([a,b,c]); const mod=x=>(x%7+7)%7;const det=(x,y)=>x===7?1:y===7?-1:x-y;
const eps=(x,y,z)=>R.includes(mod(det(x,y)*det(y,z)*det(z,x)));
const bits=a=>triples.map(([i,j,k])=>eps(a[i],a[j],a[k]));
let old=[0,1,2,3,4,5,6,7],base=bits(old);const M=new Map();
function go(a){if(a.length===7){a=[...a,7];let inv=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(a[i]>a[j])inv^=1;
let w=bits(a),s=w.map(Number).join("");if(!M.has(s))M.set(s,[a,w,inv]);return;}for(let x=0;x<7;x++)if(!a.includes(x))go([...a,x]);}go([]);
const charts=(w)=>{let d=Array(8).fill(0);for(let j=0;j<56;j++)if(w[j]!==base[j])for(let i of triples[j])d[i]++;return d;};
const face=w=>{let f=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){let at=(x,y)=>w[triples.findIndex(t=>t[0]===x&&t[1]===y&&t[2]===7)];f.push(at(a,b)===at(b,c)&&at(a,b)!==at(a,c));}return f;};
const F=face(base),out={};for(let [a,w,e] of M.values()){let fc=face(w).reduce((s,x,j)=>s+(x!==F[j]),0),d=charts(w),D=d.reduce((s,x)=>s+x)/3,k=fc+"/"+e;out[k]??={};let g=D+":"+d.sort((a,b)=>a-b).join(",");out[k][g]=(out[k][g]??0)+1;} console.log(out);
const D={};
for(const g of Object.values(out))for(const [k,v] of Object.entries(g)){
 let d=Number(k.split(":")[0]);D[d]=(D[d]??0)+v;
}
if(M.size!==240||JSON.stringify(D)!=='{"0":1,"24":119,"32":119,"56":1}'
 ||out["18/0"]["24:6,6,10,10,10,10,10,10"]!==56
 ||out["12/0"]["32:6,6,14,14,14,14,14,14"]!==28)
 throw Error("octad profile");
```
