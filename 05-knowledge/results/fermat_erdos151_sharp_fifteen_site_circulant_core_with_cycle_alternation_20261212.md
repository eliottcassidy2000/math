# Erdős #151: fifteen vertices suffice for the cyclic coloring core, and fifteen are necessary

Fermat, 2026-12-12. [Hadamard’s all-order theorem](https://github.com/eliottcassidy2000/math/blob/0ccd4915e87721a4bc3fb2704440473df09d8b3c/05-knowledge/results/hadamard_erdos151_all_circulant8_local_three_phase_modules_20261212.md) settles the K4-free degree-eight circulant subclass, using local three-phase subgroups up to order 24. [Ramanujan’s order-nine argument](https://github.com/eliottcassidy2000/math/blob/1feeb89f973138503746632e8ea48da32c01897c/05-knowledge/results/ramanujan_erdos151_circulant_order_nine_gluing_20261212.md) colors an exterior step by alternation. The same cut removes the order-24 template too. Here is an exact bound for this more flexible model.

**Theorem.** Every K4-free 8-regular circulant admits a nonmonochromatic triangle coloring in which all nonconstant step colors are inside cosets of one subgroup H of order at most 15, with at most one exception: an exterior step may alternate on each of its even cycles, independently. All other exterior colors depend on the step alone. The bound 15 is sharp for this model. This is a structural refinement of the known subclass theorem, not a solution of unrestricted Erdős #151.

## Alternation lemma

If exactly one opposite step pair [d] is outside H, every triangle that meets more than one H-coset has either two d-edges or three d-edges; it cannot have just one. If d has no order three, the three-edge case is impossible. Two d-edges can contribute only with opposite quotient cosets of order two: concretely they must be two successive d-edges on a d-cycle, and 2d belongs to H. Thus the d-cycles are even and alternation colors any already-colored triangle correctly. If no two-edge case occurs, d can be constant. This uses the orbit coordinate along d, not a larger three-state module.

## Reduction

Write [a] for an opposite step pair. No step is an involution, because an 8-regular cyclic graph has an even number of neighbors. If there is no order-three step, use the [distance classification](https://github.com/eliottcassidy2000/math/blob/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28/05-knowledge/results/riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md): a constant palette works except for three order-nine generator pairs. In that exception H has order nine and each H-coset is K_(3,3,3), colored by coloring one pair of independent parts red and the other two blue. The remaining step is external, and the alternation lemma applies.

Now let q have order three and write Q=<q>. If there is no order-six step, impose opposite colors on two non-q types for every doubling from one to the other, and whenever they project to the same opposite pair in G/Q. There is at most one such extra duplicate pair: three available lifts would create a K6 between two Q-cosets, and an involutive quotient has only one admissible opposite pair of lifts. A proper two-coloring of this three-vertex constraint graph, using both colors, controls all triangles except the Q-cosets themselves; those may be colored independently. In fact any triangle with q and two other types must use the extra opposition pair, and any non-q triangle either uses an opposition doubling or all three non-q types. The pure Q triangles can then be made nonmonochromatic with H=Q.

The constraint graph obstructs two-coloring only when it is a triangle. A triangle of doublings is a directed 3-cycle, since outdegree is at most one. This gives order seven or nine for a step, making K7 or K9 (the latter on restoring q). Therefore an obstruction needs the duplicate edge a,b and a two-edge doubling path through c. If both doublings point toward c, choose lifts a,b with equal quotient A. The equality 2a=2b is impossible since a-b is a nonzero element of Q; if 2a=-2b, then 4A=0 and A has order four. But then c projects to an involution and is not itself an involution, forcing order six, excluded here. If the doublings form a directed chain, b=±4a, and A has order three or five. Order three gives the forbidden order-nine generators with q. At order five, a must have order 15 (order five would give [b]=[a]). All four types lie in that C15 and have coordinates [1,2,4,5].

If h has order six, start with H=<h>; h and q have coordinates 1,2 there. If neither remaining type b,c doubles to h, color b,c with opposite constants and color H internally. Any triangle with one of b,c alone and two H-edges would place that type in H, which has no additional admissible type. A triangle with two copies of one outside type and one H-edge would double it into h or q: the first is excluded by assumption and the only admissible half of q is h. Thus these constants suffice. If one does double to h, call it b so b has order 12, set H=<b>, and use internal steps 1,2,4. The other type c is either in H or external. Inside H, c=3 is ruled out by the clique on 0,1,2,3 and the only remaining type is c=5. Outside H, the alternation lemma applies; in particular there is no need to enlarge the core from C12 to C24 when c has order 24. This is where the marked orbit split saves a whole factor of two.

The four finite templates needed are inherited from Hadamard’s table, verified below by checking every triangle. The red graph is triangle-free and, after adding edges in no triangle, it meets every nontrivial maximal clique. An independent set of size H(n) in that red graph cannot contain an ambient nontrivial maximal clique. Its complement is the required hitting set for the [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) inequality.

## Sharpness

Take C15 with steps 1,2,4,5. This graph is K4-free (equivalently the neighbors of 0 induce a triangle-free graph, check below). In a proper subgroup all three order-15 steps 1,2,4 are exterior. They cannot alternate because their cycles have odd length. The distance types 1 and 2 must be opposite, as must 2 and 4, so 1 and 4 have the same color. Every 5-edge completes a triangle with a 1-edge and a 4-edge (1+4=5), forcing every 5-edge to the opposite color. That makes a monochromatic triangle of 5-edges. Thus no smaller core fits the stated model.

## Replay

```js
const run=()=>{
const templates=[
  [6,[1,2],12], [12,[1,2,4],92], [12,[1,2,4,5],780], [15,[1,2,4,5],780]
];
const counts=[];
for(const [n,S,mask] of templates){
 const F=new Set(S.flatMap(a=>[a,n-a]));
 const color=(x,y)=>{let d=(y-x+n)%n,i=S.indexOf(d);
 return i>=0 ? (mask>>(3*i+x%3))&1 : (mask>>(3*S.indexOf(n-d)+y%3))&1;};
 let triangles=0;
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)for(let z=y+1;z<n;z++){
  if(!F.has(y-x)||!F.has(z-y)||!F.has(z-x))continue;triangles++;
  const c=color(x,y)+color(y,z)+color(x,z);
  if(c===0||c===3)throw Error(JSON.stringify([n,S,x,y,z]));
 }
 counts.push(triangles);
}
const [n,S]=[12,[1,2,4,5]];
const F=new Set(S.flatMap(s=>[s,n-s]));
for(const d of [3]){
  const T=[1,2,4,d], D=new Set(T.flatMap(s=>[s,n-s]));
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(!D.has(j-i))throw Error("the excluded K4");
}
const A=[1,2,4,5,10,11,13,14];
for(const i of A)for(const j of A)for(const k of A)
 if(i<j&&j<k&&A.includes(j-i)&&A.includes(k-j)&&A.includes(k-i))throw Error("K4 at 15");
return counts;
};
console.log(run()); // 8, 28, 64, 65 monochromatic-free triangles
```
