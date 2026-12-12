# A linear obstruction bound for forks with a small cover of the holes

**Proved.** In the fixed-palette two-fork model, call a pair a hole if
neither fork constrains it. Suppose the graph of holes has a vertex
cover of size h. Every incompatible instance has an incompatible
induced instance on at most

    max(5, h + min(3·2^h, 12h−6)) ports   (h≥1).

At h=0 the bound is five, as in the
[no-hole theorem](https://github.com/eliottcassidy2000/math/blob/0e00ff9bca64343c2cf173ef4da9c6d5ce6e0409/05-knowledge/results/nemenyi_erdos151_no_hole_fork_five_local_obstruction_20261212.md).
The key new lemma: if the unpinned no-hole part is feasible, fixing
some of its ports makes it fail only if at most **two** of those
pins already conflict on at most **three** ports. Eliminating the
dense part thus gives a 2-CNF formula entirely on the hole cover,
with a small tagged witness for every clause.

The dependence on h cannot be made sublinear: take both collision
graphs to be a single odd cycle on n≥5 ports. Its hole cover has
minimum size n−2, since an independent set of its hole graph is
a clique of the original cycle. The whole odd cycle is a minimal
obstruction. This complements [Hardy's exact repair-cost bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797093534670869):
the parameter here controls **witness size**, not the number of
ports that must be released. It does not address unrestricted #151.

## 1. A pinned dense obstruction is small

In the no-hole part write D for the first collision graph and
E for the second. Choose a feasible reference partition (Q,I),
where Q is independent in E and I in D. Q is a clique in D,
while I is a clique in E (the union of the two graphs is complete).
In any feasible reassignment at most one original vertex from each
side can move. This remains true on every induced subset.

A pin requires a specified vertex to lie on a specified side.
If one vertex has opposing pins, they give a one-vertex witness.
Otherwise call a pin wrong if it disagrees with the reference.

- If at least two wrong pins come from the same side, those pins
  violate the one-move limit on just their two vertices.
- If there is one wrong pin from each side, their two moves are
  forced and exhaust both allowances. They cannot conflict with
  each other, because they are still on different sides. If the
  reassignment fails, one of them conflicts with a stationary
  vertex on its target side. Both pins and these at most three
  vertices witness failure.
- If there is only one wrong pin, its move is forced. The only
  possible further move comes from its destination side.
  If the forced move has no conflicting vertex there, it works.
  If it conflicts with at least two, retain any two as a witness.
  If there is exactly one, it must switch sides. This is impossible
  either because a correct pin fixes it, or because it conflicts
  with a stationary vertex after switching. Retain the opposing
  pin if needed and at most three vertices.

No wrong pins means the reference still works. Thus every pin failure
in an otherwise feasible outside instance is witnessed on ≤3 vertices
with ≤2 pins, retaining the named vertices rather than just counts.

## 2. Project onto the hole cover

Let C be the hole cover, O the remaining ports. There are no holes
inside O. If O is already infeasible, the five-port theorem applies.
Otherwise choose its feasible reference partition ignoring C.

Assigning a value to one port in C either leaves each outside port
free or pins its value, according to the same-color constraint
on their pair. Enumerate all singly or doubly prescribed values
on C. Whenever the pins they imply in O are infeasible, forbid
that assignment by a unit or binary clause on C. Tag that clause
with a witness using at most three outside ports, found by the
preceding lemma. Multiple pins from one specified core value are
allowed. Also keep the original constraints among core ports.

An assignment on C extends exactly when this formula accepts it.
One direction follows from the tagged witnesses. Conversely if all
its implied pins in O together fail, the pinned lemma extracts at most
two of them. Those are induced by at most two prescribed core values,
so the assignment violates a listed clause.

If this 2-CNF is unsatisfiable, the
[Aspvall–Plass–Tarjan implication-graph criterion](https://mathweb.ucsd.edu/~sbuss/CourseWeb/Math268_2007WS/2SAT.pdf)
gives a directed path from some literal to its negation and one back.
Simple paths have at most 2h−1 arcs each. Retain C and the tagged
outside witnesses for only the clauses of these two paths.
There are at most 4h−2 such clauses, hence at most 12h−6 outside
ports are needed. The subinstance is still infeasible, since every
retained implication still holds on those ports. Alternatively for
each of the at most 2^h core assignments that satisfies the original
core constraints, retain a witness of its failure to extend. This
uses at most 3·2^h outside ports. Take the smaller construction.
The h=1 bound is seven; the constant in this estimate is not claimed
sharp. For h≥1 every witness has at most O(h+1) ports, and hence
branching on one port of a witness gives fixed-parameter route release
in h plus the requested number of releases.

## Archive cues about 2, 3 and 5

[October's divisor-to-tetrahedron map](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/session17_prime_shapes_20261020/PRIME_BALANCE_TETRAHEDRAL_BRIDGE.md)
has exactly three doubled fibres among seven. The shared move is to
label the exceptional fibres explicitly: here at most two core
assignments supply the pins of one witness, rather than recording a
single aggregate count. The
[five-contact-cell Borsuk construction](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/borsuk_four_five_parts_near_jung_contact_cells_20261210.md)
is a distinct occurrence of five, now a metric covering count, not
the unpinned no-hole obstruction bound. The concrete analogy is
testing exact contacts after a chosen mark, not an implication
between Borsuk and #151.

## Replay

The replay tested 1,082 randomly generated instances with a feasible
no-hole exterior, 3,217 pinned reductions, and
2,698 incompatible pin sets against the ≤3-port and ≤2-pin test.
It checked 709 incompatible lift unions and the minimal odd-cycle
family through length 15. The proof, not the finite run, gives the
linear bound.

```js
console.log((function() {
const vs=n=>Array.from({length:n},(_,i)=>i);
function feasible(M,V,pins=[]){
 for(let x=0;x<1<<V.length;x++){
  const b=i=>x>>V.indexOf(i)&1;
  if(pins.some(([v,y])=>b(v)!==y))continue;
  let ok=true;
  for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
   const a=b(V[i]),c=b(V[j]);if(a===c&&(M[V[i]][V[j]]>>a&1))ok=false;
  }
  if(ok)return x;
 }return -1;
}
function sets(V,k,f,start=0,W=[]){
 if(!k)return f(W);
 for(let i=start;i<=V.length-k;i++)if(sets(V,k-1,f,i+1,W.concat(V[i])))return true;
 return false;
}
function witness(M,O,pins){
 for(let sz=1;sz<=3;sz++){
  let answer=null;
  sets(O,sz,W=>{
   const P=pins.filter(([v])=>W.includes(v));
   for(let j=0;j<P.length;j++)for(let k=j;k<P.length;k++){
    if(feasible(M,W,[P[j],P[k]])<0){answer=W;return true;}
   }
   return false;
  });
  if(answer)return answer;
 }return null;
}
let seed=588301652;
const rnd=k=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%k;};
let eligible=0,pinnedCases=0,conflicts=0,lifts=0,largest=0;
for(let t=0;t<3000;t++){
 const n=5+rnd(5),h=1+rnd(3),C=vs(h),O=vs(n).slice(h);
 const M=vs(n).map(()=>vs(n).map(()=>0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)M[i][j]=M[j][i]=i<h?rnd(4):1+rnd(3);
 if(feasible(M,O)<0)continue;eligible++;
 const U=new Set(C);
 let live=false;
 for(let x=0;x<1<<h;x++){
  const b=i=>x>>i&1;
  if(C.some(i=>C.some(j=>i<j&&b(i)===b(j)&&(M[i][j]>>b(i)&1))))continue;
  const P=C.flatMap(i=>O.filter(j=>M[i][j]>>b(i)&1).map(j=>[j,1-b(i)]));
  pinnedCases++;
  if(feasible(M,O,P)>=0){live=true;continue;}
  conflicts++;
  const W=witness(M,O,P);if(!W)throw Error("pinned witness");
  for(const v of W)U.add(v);
 }
 if(live!==(feasible(M,vs(n))>=0))throw Error("projection mismatch");
 if(!live){
  if(feasible(M,[...U])>=0)throw Error("union witness");
  lifts++;largest=Math.max(largest,U.size);
 }
}
for(let n=5;n<=15;n+=2){
 const M=vs(n).map(()=>vs(n).map(()=>0));
 for(let i=0;i<n;i++)M[i][(i+1)%n]=M[(i+1)%n][i]=3;
 if(feasible(M,vs(n))>=0||vs(n).some(x=>feasible(M,vs(n).filter(y=>x!==y))<0))
  throw Error("odd-cycle sharp order");
}
return {eligible,pinnedCases,conflicts,lifts,largest};
})());
```
