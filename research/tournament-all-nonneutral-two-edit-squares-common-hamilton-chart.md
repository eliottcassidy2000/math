# All nonneutral two-arc edit squares admit a common strict Hamilton chart

26 December 2026. The [one-edit common-path theorem and weight identity](https://github.com/eliottcassidy2000/each-problem/commit/e4cab9368cbedd2b99ff4eecc955fbb7adbe4e29) and [two-edit inclusion-exclusion / fused-block formula](https://github.com/eliottcassidy2000/each-problem/commit/3843db2477d21b5dcb3837cde2ecbdcf542c49eb) distinguish literal edge deletion from orientation reversal. The two-edit path existence fails in general even if both first moves are nonneutral. Here is the all-order repair: **if every edge of the labeled edit square projects to a nonloop ordinary tournament-metagraph edge, then all four boards have a common Hamilton path.** In fact a named witness on at most six vertices containing the edited endpoints suffices.

## 1. Statement and merge lemma

Fix a tournament T and two distinct unordered pairs e,f. The labeled square consists of T, T^e, T^f, T^{ef}, where superscript means reversing just those marked arcs. Say a pair is a twin pair if both endpoints have identical orientation to every vertex outside the pair. Its reversal is neutral in the ordinary metagraph, realized by transposing the endpoints.

The stronger local theorem is: if none of the four square edges reverses a twin pair in its source, there is a Hamilton path in T with e,f deleted. Thus it is common to all four boards. A nonloop edge cannot reverse a twin pair, giving the asserted square theorem. The same sufficient condition holds in the converse-merged metagraph: nonloop there implies nonloop ordinarily.

It is enough to construct a path on a set U containing all endpoints of e,f. Choose any directed Hamilton path on the complement, then merge the two ordered lists by repeatedly taking the head beating the other head (if one list is exhausted, append the rest). The preceding head beats either possible next head, and all cross-list arcs exist. The missing edges are internal to U and never used. This preserves both list orders. In particular, fixing a witness path on U and a deterministic merge gives at least H(T-U) common spanning paths by distinct restrictions to the complement.

## 2. Disjoint edited pairs

Let e={a0,a1}, f={b0,b1}. Ignoring the missing edges, the induced core is an oriented K_(2,2). If it has a directed alternating spanning path, use it. Otherwise either the a-pair has the same two orientations toward the b-pair, or the b-pair has the same two orientations toward the a-pair. To see this, view the cross orientations as a 2x2 bit matrix. Unless two rows coincide or two columns coincide, it either has three equal bits and one opposite bit (a directed three-edge path), or is checkerboard (a directed four-cycle). Both give a spanning path.

If exactly one pair, say the a-pair, is twins *on this core*, then one b-vertex beats both a-vertices and the other loses to both (rename b0,b1 accordingly). Since e is not a global twin pair, some w outside the core distinguishes its endpoints. Rename a0,a1 so a0->w->a1. Then
```
b0 -> a0 -> w -> a1 -> b1
```
is the required five-site path.

If both pairs are twins on the core, all four cross arcs point one way, say a->b. Each pair has an outside distinguisher. If distinct w,z can be selected, form the two disjoint paths a0->w->a1 and b0->z->b1, renaming within each pair as required. Head-merge them, retaining the internal orders, to produce a six-site path. If the witnesses coincide at w, choose the two internal orders as above and use
```
a0 -> b0 -> w -> a1 -> b1.
```
Every case uses at most six vertices and keeps all four edited endpoints. For disjoint pairs, being a twin pair does not depend on the other edit, so no extra square assumption is needed: both marked pairs merely need to be nontwins in T.

## 3. Meeting edited pairs

Write e={v,a}, f={v,b}, and assume a->b after renaming. Suppose v and a have no outside distinguisher on V\{v,a,b}. One of the two possible orientations of vb is v->b, making v,a twins (they agree at b and at every outside site). The e-side of the square at that orientation is therefore a twin reversal. Similarly, if v,b have no outside distinguisher, setting a->v makes the f-side a twin reversal. Under the hypothesis, both outside distinguishers must exist.

If some w has v->w->a, the path v,w,a,b works. If some w has b->w->v, use a,b,w,v. Otherwise every outside distinguisher of v,a gives a->w->v, and every outside distinguisher of v,b gives v->z->b. Both exist and w != z, since w->v->z is required. Hence
```
a -> w -> v -> z -> b
```
works. This case needs at most five sites.

The conclusion is not that a neutral square side prevents a common Hamilton path: it is a necessary condition for failure, not sufficient. The directed triangle with two arcs marked has no common path, and its square has neutral sides. Adding arbitrary ordinal shoulders preserves that failure.

## 4. Exact joint chart weight

For an ordered class-labeled walk A0,A1,A2 with edits e then f, e != f, and optionally the complementary class A1' after f alone, let W count ordered strict-chart two-tile walks with those same ordinary classes (optional fourth class imposed). Then
```
n! W = sum_(T,e,f satisfying the marked class constraints) H(T-{e,f}).
```
Count quadruples (T,e,f,P) with P avoiding both named pairs. Each P defines exactly one labeling of its positions by the fixed increasing Hamilton spine; every ordered chart witness and every identification of those positions with the n names gives a quadruple. This extends the one-edit identity, without multiplying separate one-edit counts or erasing endpoints. If unordered square directions are used instead, one must divide by two only when the specification counts both orders symmetrically.

The joint weight is H(T)-H_e-H_f+H_ef, where H_e counts paths using the named oriented arc. The fused-block method in the cited two-edit note evaluates H_ef. The additional theorem here is its positivity for all-nonloop squares, not a new inclusion-exclusion formula. The six-site proof even supplies a lower bound from the complementary tournament.

## 5. Finite independent replay

Using ordinary class representatives and every unordered pair of edits, the following exact census reproduces the no-failure statement. The columns count absent common paths by the number of nonneutral sides of the square (ordinary graph, with multiplicity of named edit pair per representative).

|n|classes|missing common path|0 sides|2 sides|3 sides|4 sides|
|---:|---:|---:|---:|---:|---:|---:|
|6|56|268|12|108|148|0|
|7|456|1033|39|426|568|0|

Standalone JS:
```js
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]]}
for(let n of [6,7]){
 let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 let id=Array.from({length:n},()=>Array(n).fill(-1));pairs.forEach(([i,j],k)=>{id[i][j]=id[j][i]=k});
 let ps=perms([...Array(n).keys()]);
 function arc(m,i,j){return ((m>>id[i][j])&1)===(i<j?1:0)}
 let M=1<<pairs.length,C=new Int32Array(M).fill(-1),reps=[];
 for(let x=0;x<M;x++)if(C[x]===-1){reps.push(x);for(let p of ps){
  let v=0;pairs.forEach(([i,j],k)=>{if(arc(x,p[i],p[j]))v|=1<<k});C[v]=x;
 }}
 let counts={};
 for(let x of reps){
  let paths=ps.filter(p=>p.slice(1).every((v,i)=>arc(x,p[i],v))).map(p=>p.slice(1).reduce((s,v,i)=>s|(1<<id[p[i]][v]),0));
  for(let e=0;e<pairs.length;e++)for(let f=e+1;f<pairs.length;f++){
   if(paths.some(p=>!(p&((1<<e)|(1<<f)))))continue;
   let y=x^(1<<e),z=x^(1<<f),w=y^(1<<f),cl=[x,y,z,w].map(a=>C[a]);
   let ne=+(cl[0]!==cl[1])+(cl[0]!==cl[2])+(cl[1]!==cl[3])+(cl[2]!==cl[3]);
   counts[ne]=(counts[ne]||0)+1;
  }
 }
 if(counts[4])throw Error("nonneutral square");
 console.log(n,reps.length,counts);
}
```

## Archive connections and scope

- [S5 July discrete Bonferroni certificate](https://github.com/eliottcassidy2000/math/commit/d64efd41733f813db96c793dc2e931114c66ca4e) derives an integer live-witness bound from a histogram, not marginal sums alone. Its exact inclusion-exclusion mechanism transfers; its LRC bounds do not.
- [Hamilton-spine fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) separate a physical spine chart from an ordinary class. The present witness keeps even the changed endpoints, so two edits lift into one chart rather than independently chosen charts.
- [Universal cycle detachment](https://github.com/eliottcassidy2000/math/commit/04799efd0e53241750e0005d5a99b73a75e1fb94) similarly glues local port data before forgetting labels. It does not itself imply the Hamilton path theorem.
- Next: three-edge edit cubes may require witnesses with more complex shared endpoint structure. Does the all-nonloop condition suffice? The two-edge result does not assert this.
