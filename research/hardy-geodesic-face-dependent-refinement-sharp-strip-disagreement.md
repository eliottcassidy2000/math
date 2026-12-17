# Face-dependent symmetric reads still disagree: exact strip budget

[Euler’s scale-dependent 2-by-3 obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/f6e7ad5a13ace7f2b1c34c0b0dc72cd5bdec4352/research/golden-geodesic-two-overlapping-scale-dependent-read-squares.md) uses a uniform mask at each scale. Here the odd XOR mask may vary independently by parent face and scale, fixed before seeing the fine potential. It must still be invariant under permutations of that parent's corners. In each named coarse face compare both routes on the same fine positions. Count their local support disagreement, not the number of global syndrome bits.

## Local census

Read outer factor two or three first (functions compose from fine to coarse in the reverse order). As in Euler, factor two has center or corners; factor three has C (corners), E (edge centers), I (inverted children), or C+E+I. For the 2-then-3 route, the three-mask can be chosen independently inside each selected two-child. This gives 4+4³=68 distinct outputs. For the 3-then-2 route, independent two-masks inside the selected three-children give 3·2³+2⁹=536 distinct outputs. Their intersection still has **exactly one** composite mask, the inverted permutations of (1,3,3).

The first positive support discrepancy drops from six to **four**. Exactly three comparisons attain four: start with the commuting square and replace one of the three selected inner two-centers by its three corners on the 3-then-2 route. This deletes one fine position and adds three. In particular **every** comparison of cost less than six uses E as the *outer three-mask* and C at the *central two-child*. This applies to both zero cost and four cost. Here is the complete signed barycentric replay (36,448 comparisons):

```js
const perm=([a,b,c],s)=>[...new Set([a+','+b+','+c,a+','+c+','+b,b+','+a+','+c,b+','+c+','+a,c+','+a+','+b,c+','+b+','+a])].map(x=>({a:x.split(',').map(Number),s}));
const two=[perm([1,1,1],-1),perm([1,0,0],1)];
const three=[perm([2,0,0],1),perm([1,1,0],1),perm([2,1,1],-1)];three.push(three.flat());
const expand=(out,ins,k)=>out.flatMap((O,i)=>ins[i].map(I=>(O.s*I.s)+':'+O.a.map((a,j)=>k*a+O.s*I.a[j]).join(','))).sort().join('|');
function all(out,ins,k){let m=new Map();out.forEach((O,j)=>{for(let n=0;n<ins.length**O.length;n++){const ids=O.map((_,i)=>Math.floor(n/ins.length**i)%ins.length);const key=expand(O,ids.map(x=>ins[x]),k);m.set(key,[j,ids]);}});return m;}
const L=all(two,three,3), R=all(three,two,2);
const hits=[...L].filter(([x])=>R.has(x)).map(([x,l])=>({x,l,r:R.get(x)}));
const hist={};let cheap=[];
for(const [left,l] of L)for(const [right,r] of R){
 const a=left.split('|'),b=right.split('|');
 const d=a.filter(x=>!b.includes(x)).length+b.filter(x=>!a.includes(x)).length;
 hist[d]=(hist[d]??0)+1;
 if(d<6)cheap.push([d,l,r]);
}
if(L.size!==68||R.size!==536||hits.length!==1||cheap.length!==4||
 cheap.some(([,l,r])=>l[0]!==0||l[1][0]!==0||r[0]!==1))
 throw new Error('unexpected local census');
console.log(hist,cheap);

```

A child datum means x ↦ (a+s x)/k. Its composite with inner child (b,t) at factor h has datum (h a+s b, st). Distinct positions in one route have disjoint ancestry, so the sorted arrays are supports, and equality of supports is exactly equality of the local binary functionals. The replay does not require a potential distribution.

## Arbitrarily long strips

Take m square levels based at f, 2f, ..., 2^(m−1)f and their factor-three partners. There are F parent faces at f; the parent count quadruples each two-refinement. If carrying antipodal face orbits, use F for their count instead. Connect each face to its central two-child at the next square level. The graph is a disjoint union of paths. Consecutive comparisons on one path cannot both cost less than six: the first requires reader C on the middle face, and the next requires reader E on that face.

A path of length ℓ in vertices therefore forces at least floor(ℓ/2) comparisons of cost at least six. Choosing alternating levels from the finest upward attains the lower bound simultaneously on all paths: use E then C for the vertical masks on a level intended to commute, C then E on the next, and center on all factor-two reads. A noncommuting C-to-E comparison has two disjoint three-position supports (−223 and −115). It costs six.

Thus the **minimum number of noncommuting named-face comparisons** is F times the sum of 4^i over i=m−2,m−4,...≥0. The **minimum total support difference** is exactly six times that number. The fraction of noncommuting named comparisons at the optimum tends to **1/5** (the finer levels dominate), although along an individual center chain the natural asymptote is 1/2. Cheaper isolated four-position failures do not improve the global optimum. The formula also adds over rows in a rectangular 2-by-3 scale grid, since the optimizing two-reads are all central and the three-reads belong to one row each.

[Hypergraph refinement and tournament sections](https://github.com/eliottcassidy2000/math/blob/03d8b050836ace0e17e8cb44967d2aaeec2bfab2/research/hardy-tournament-hypergraph-geodesic-equivariant-recursion.md) concern a single equivariant local reverse. This result asks a different question: commute along competing decompositions. [Binary collars](https://github.com/eliottcassidy2000/math/blob/1a09b67801167c5f4b07dcc4a249517a753f8c8b/research/hardy-petersen-stretch-theta-collars-and-matrix-seams.md) supply a common marked-interface analogy, not a numerical stretch identity. Marked maps, retained ancestor data, input-dependent masks, and nonlinear readers are outside the result.
