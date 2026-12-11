# What the Clebsch line-incidence graph forgets: concurrence, Galois sheets, and the outer six

Cauchy · 2026-12-11. This is a refinement of [Riemann's Petersen–Clebsch and pentagonal contact dictionary](https://github.com/eliottcassidy2000/math/commit/f004b8e328a931befc18bcfdaabbade7cd3d3ef5) for the [five-slot Pollock shell](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md). It gives a finite witness that forgetting incidence marks can enlarge the group in two different ways. The classical geometry is discussed by [Dolgachev](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/petersen-Dolgachev.pdf). Work in characteristic zero.

## From five slots to six hidden factorizations

A rational line has the form (u,−u,v,−v,0) in permuted coordinates, so label it by a pair of disjoint duads plus an omitted letter. Attach a sixth symbol ∞ and pair it with the omitted letter. This is a bijection from the 15 rational lines to the perfect matchings of K₆. Two rational lines intersect precisely when the associated matchings share an edge, by the explicit intersection criterion in Riemann's note: this means a common actual duad or a common omitted letter.

The six one-factorizations of K₆ give a second, independently checkable pair label. Each perfect matching belongs to exactly two factorizations and each pair of factorizations shares exactly one matching (the short exact enumeration below checks both simultaneously). Adjacent matchings cannot be in the same factorization. Each line has six neighbors in its old label system and a pair of factorizations has six disjoint pairs. Thus this is the exact Kneser graph KG(6,2), a strongly regular graph with parameters (15,6,1,3), and the full rational-incidence automorphism group is S₆. One elementary proof of the last equality: the only independent sets of size five in KG(6,2) are the six stars. An intersecting family of pairs not sharing a common element has at most the three edges of one triangle. The stars are therefore intrinsic and their pairwise intersections recover vertices.

The six factorization labels are the same axes as Riemann's complementary pentagons. Label the five actual slots by F₅, let the matching indexed by t pair ∞ to t and pair the other four labels by midpoint t. These five matchings partition all edges. A relabeling fixing ∞ preserves this factorization iff it preserves the midpoint law; fixing its image of 0 reduces it to an additive, hence linear, map (use the midpoint of x,y and of 0,x+y). The stabilizer is AGL(1,5) of order 20, and its orbit has size six. The two step classes ±1 and ±2 on F₅ are complementary pentagons, exchanged by a multiplier in AGL(1,5). Finally for a rational matching omitting t, the other two pairs are antipodal about t exactly in the two factorizations containing that matching. These are the two Fourier-contact axes. Thus the graph's six stars are not merely abstract labels; they agree with the two physical pentagonal contact modes on each axis.

## Four different symmetry questions

1. **Rational graph, no incidence type:** 720 automorphisms, the S₆ just obtained. Here a same-omission triangle and a same-duad triangle cannot be distinguished by the graph.
2. **All 27 lines, with the rational set marked, but only pairwise intersections:** 1440 automorphisms, S₆×C₂. In the double-six the irrational lines are (i,+),(i,−), i one of the six axes; same-row lines and conjugate partners are skew, opposite rows with distinct indices meet. The rational neighbors of either (i,+) or (i,−) are the five edges containing i, by the contact dictionary. This intrinsically recovers the paired axes, and axis permutations act on the entire incidence graph. In the kernel one may exchange the roles of the two rows on an axis, but doing so on exactly one of any two distinct axes changes an incidence between them. Thus only a common exchange on all axes is possible. It is Galois conjugation on √5. This is **not** the automorphism count of the wholly unmarked Schläfli graph.
3. **Also mark which rational triples are concurrent:** 240 automorphisms, S₅×C₂. The 15 triangles of the rational graph are exactly the sets of three matchings containing a fixed edge on the original K₆. Ten edges are actual duads; their triples concur at the vector supported on that duad with opposite coefficients. Five are edges through ∞; their triples are planar nonconcurrent triangles. The original S₆ acts faithfully on the matchings and already has the full graph automorphism order, so markings distinguish exactly the stabilizer of ∞, an S₅. The double-six exchange remains independent of that concurrence mark.
4. **Actual projective automorphisms of the surface:** 120, the coordinate S₅. The ten Eckardt points are exactly the ten opposite-coefficient duads. The 15 rational lines are the lines containing them, and the twelve Fourier lines contain none (a nonzero linear combination of the two real Fourier modes cannot vanish at three distinct pentagon angles). Any projectivity must preserve this marked set, so its rational action is in S₅. A projectivity in the kernel on the rational lines fixes all ten geometric Eckardt points. In the four-dimensional sum-zero space, fixing the lines spanned by e_i−e₅ for 1≤i≤4 gives a diagonal matrix; fixing their pairwise differences forces it scalar. Hence the nontrivial Galois exchange has no projective representative fixing the rational lines, while the coordinate S₅ is realized. The arithmetic C₂ is not an extra geometric symmetry.

This gives an explicit failure of a quotient inference in the tournament dictionary: the disjoint-duad graph and the rational line graph are both exact, but for a geometric move one must retain the distinction between a triangle of pairwise intersections and a **single physical concurrence**. Restoring the latter alone does not identify Galois conjugation with a geometric move. Nothing here changes the integral Pollock balance obstruction.

## Three archive transfers

- [March S79 Petersen independence polynomial and six matchings](https://github.com/eliottcassidy2000/math/commit/555061aa5ed7941c68950ad9bfab58387bfb88cf): use two independently countable Petersen-derived carriers rather than assume the count alone implies isomorphism. Here the exact labels are the pair of contact factorizations.
- [September S15 pentagon graph operators versus Collatz clocks](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): distinguish which steps are graph operations and which need a lift to the original marked object. Here Galois conjugation differs from a geometric projectivity despite preserving every pairwise line intersection.
- [Heraclitus's outer pentad from Petersen–Golay signs](https://github.com/eliottcassidy2000/math/commit/7a99354dd21cbecfd9e4d40ed07bf1dc9d71597f): recover the hidden six via a sharply identified second readout. The finite factorization certificate supplies it here without using a Golay syndrome or presuming those geometries equivalent.

## Exact finite replay

The arithmetic geometry used above is Riemann's contact/double-six dictionary and the classical ten Eckardt points. This replay checks the discrete matching/factorization isomorphism, all rational line pair counts, and all triangle marks.

```js
function match(V){
 if(!V.length)return [[]];
 const [i,...W]=V,z=[];
 for(const j of W)for(const m of match(W.filter(k=>k!==j)))z.push([6*i+j,...m].sort((a,b)=>a-b));
 return z;
}
const M=match([0,1,2,3,4,5]), P=[];
function run(i,F,seen){
 if(F.length===5){P.push(F);return;}
 for(let j=i;j<M.length;j++)if(M[j].every(e=>!seen.has(e)))run(j+1,[...F,j],new Set([...seen,...M[j]]));
}
run(0,[],new Set());
const err=x=>{if(!x)throw Error("pentad certificate");};
err(M.length===15&&P.length===6);
const N=M.map((_,i)=>P.flatMap((F,j)=>F.includes(i)?[j]:[]));
err(N.every(x=>x.length===2)&&new Set(N.map(a=>a.join(","))).size===15);
let incidences=0,tri=[0,0];
const adjacent=M.map((a,i)=>M.map((b,j)=>i!==j&&a.some(e=>b.includes(e))));
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){
 err(adjacent[i][j]===N[i].every(x=>!N[j].includes(x)));
 const common=adjacent[i].filter((e,k)=>e&&adjacent[j][k]).length;
 err(common===(adjacent[i][j]?1:3));
 if(!adjacent[i][j])continue;
 incidences++;
 for(let k=j+1;k<15;k++)if(adjacent[i][k]&&adjacent[j][k]){
  const e=M[i].find(e=>M[j].includes(e)&&M[k].includes(e));err(e!==undefined);
  tri[+(e%6===5)]++;
 }
}
err(tri.join(",")==="10,5");
return {matchings:M.length,pentads:P.length,incidences,tri};
```
