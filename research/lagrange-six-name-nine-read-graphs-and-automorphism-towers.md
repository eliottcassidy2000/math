# The ten optimal six-name signed banks and their ordinary automorphism towers

The [deficit-two proof](https://github.com/eliottcassidy2000/math/blob/363b9424d27202a247f1f58987fddb2c9fae90e3/research/lagrange-even-pool-hamming-deficit-two-exact-switch.md) gives nine reads for six names, with one wrong reply and unknown global sign. [Weil's independent lower bound at the perfect Hamming length](https://github.com/eliottcassidy2000/math/blob/65421a0c3077cd0b12862591279089f4f10f7a7f/research/weil-even-pool-hamming-deficit-two-hole-obstruction.md) counts pair disagreements. Here that same count gives a graph dictionary and an exact classification at the optimal length. The [even-pool concept](https://github.com/eliottcassidy2000/abstract-structures/blob/80f9da8de7da44b6d3cf68e94d9fd028a25784bc/concepts/curvature-and-duality/signed-odd-read-erasure-exact-roof.md) permits column complementation, but concerns one erasure instead.

Normalize each nontrivial even query at six names to the two-element shore of its two-versus-four split. Flipping the query answer is known and costs no calibration. The bank modulo read order, read complementation, and choice of physical copy is a multigraph on six names. The two names i,j have transcript distance equal to their two-vertex cut
d(i)+d(j)−2m(i,j), with m the edge multiplicity. Signed recovery with one wrong reply at length Q requires all these cuts in [3,Q−3]. In particular this is *not* the maximum over arbitrary cuts of the graph.

## Why eight reads fail, without a search

Every edge contributes eight to the sum of the fifteen cuts. For Q=8 the sum is 64, so the parities cannot all agree: if they did, every cut would equal four. The two degree parity classes have sizes 2 and 4. Let t be the total degree of the smaller class. Its one internal multiplicity is (t−4)/2, so precisely four edges (with multiplicity) cross the classes. In the larger class the equal-parity cut equation forces the internal degree of vertex j to be d(j)+(16−t−12)/2. Thus its external degree is the same at every vertex, necessarily one. This gives t=6. The small class has one internal edge.

* If the smaller class has even degrees they must be 2 and 4. The other class has total degree ten and positive odd degrees, with pairwise sums at least four. Its degrees are 1,3,3,3. The degree-four vertex must meet all three degree-three vertices (or a cut would be seven), leaving the degree-two vertex to meet degree one (cut one).
* If the smaller class has odd degrees they are 1,5 or 3,3. The larger class has even degrees 2,2,2,4. In the 1,5 case the degree-five vertex must meet all four vertices, giving cut seven with degree four. In the 3,3 case degree four would have to meet both smaller-side vertices or give a cut of seven, but it has external degree one.

Padding shorter physical banks by additional queries shows they cannot work either.

## Nine reads: ten normalized types

There are exactly 1,960 labelled graphs with nine edges meeting all cut constraints, all simple, and ten isomorphism types. Minimum nine is therefore attained without repeated logical queries. Each edge gives a legal physical even pool. Strings below encode multiplicities in lexicographic pairs 01,02,...,45.

| Representative | Sorted degrees | Labelled copies | Stabilizer |
|---|---|---:|---|
|000000111111111|033444|60|S3 × C2|
|000010110111111|123444|360|C2|
|000010111111011|133335|90|D8 (order eight)|
|000110101110111|222444|120|S3|
|000110101111011|223335|360|C2|
|000110111111001|223344|180|C2 × C2|
|000111100101111|223344|360|C2|
|000111101110110|233334|360|C2|
|001110111111000|333333|10|S3 wr C2 (K3,3)|
|001111011101100|333333|60|S3 × C2 (triangular prism)|

The first entry is an isolated vertex plus K5 missing one edge. The D8 entry is a universal vertex plus an isolated vertex and a four-cycle on the remaining chart. In the S3 entry the degree-four vertices form a triangle, and the degree-two vertices correspond to its three edges. The order-four group can be distinguished from C4 by its three involutions in the replay.

The normalized graphs thus yield seven terminating and three abstractly looping stabilizer towers. C2 reaches the trivial complete group in one rung, C2 × C2 reaches S3 in one, and S3 is complete already. D8 and S3 × C2 repeat their abstract isomorphism type at each ordinary Aut step but remain noncomplete. For the latter the shear from the nontrivial sign of S3 to the central C2 prevents completeness.

In particular the two cubic banks have the *same degree sequence*, but the prism loops while K3,3 first becomes complete at rung two. Indeed write its graph stabilizer as V ⋊ D8 for V=F3² and D8 the signed permutation matrices. In any such faithful affine semidirect product with a 3'-group H, V is characteristic (normal Sylow 3), complements are conjugate by V, and an automorphism fixing the complement setwise is exactly one member of N_GL(V)(H). Hence the next group is V ⋊ N_GL(V)(H). Here D8 has index two in a Sylow 2-group of GL2(3) of size 16, and its centralizer in GL2(3) is the scalar C2. Since Aut D8 has order eight, its normalizer is exactly that Sylow 2-group. The Sylow is nonnormal: the transvection [[1,1],[0,1]] conjugates diag(1,−1) to a distinct reflection, and the product of these two reflections has order three; they cannot both lie in a 2-group. The Sylow normalizer is therefore itself. The group at rung two is centerless by faithfulness and V^H=0, and every automorphism there is inner.

This is an ordinary tower of the *normalized query graph*, not a tower of the whole slab or a claim about Collatz. The prism versus K3,3 contrast is a concrete example of two equal-budget, equal-degree banks with different tower behavior.

## Replay

~~~js
const E=[]; for(let i=0;i<6;i++) for(let j=i+1;j<6;j++) E.push([i,j]);
const P=[]; function perms(a=[]) {
 if(a.length===6) P.push(a);
 else for(let i=0;i<6;i++) if(!a.includes(i)) perms([...a,i]);
} perms();
const ep=P.map(p=>E.map(([i,j])=>E.findIndex(([a,b])=>
 (a===p[i]&&b===p[j])||(a===p[j]&&b===p[i]))));
const cuts=E.map(([a,b])=>E.flatMap(([i,j],k)=>
 ((i===a||i===b)!==(j===a||j===b))?[k]:[]));
const M=new Map(), x=Array(15).fill(0);
function visit(j,n) {
 if(j<14) { for(let a=0;a<=n;a++){x[j]=a;visit(j+1,n-a)} return; }
 x[j]=n;
 if(cuts.some(c=>{const s=c.reduce((t,k)=>t+x[k],0); return s<3||s>6})) return;
 if(Math.max(...x)>1) throw Error("multiedge survived");
 const S=ep.map(p=>p.map(k=>x[k]).join(""));
 const key=S.reduce((a,b)=>a<b?a:b);
 M.set(key,1+(M.get(key)||0));
}
visit(0,9);
if(M.size!==10 || [...M.values()].reduce((a,b)=>a+b,0)!==1960) throw Error("census");
for(const [key,size] of M) {
 const orders={};
 for(let k=0;k<P.length;k++) if(ep[k].map(i=>key[i]).join("")===key){
  const p=P[k]; let s=p,o=1;
  while(s.some((x,i)=>x!==i)){s=s.map(i=>p[i]);o++}
  orders[o]=1+(orders[o]||0);
 }
 if(Object.values(orders).reduce((a,b)=>a+b,0)*size!==720) throw Error("orbit");
 console.log(key,size,orders);
}
~~~
