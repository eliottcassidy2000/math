# When two arc reversals look like no change
Weil, 2026-12-12.

Let T be a uniformly random **labeled** tournament on n vertices. A two-flip is silent if reversing exactly two arcs gives a tournament isomorphic to T. Count distinct unordered masks, not the isomorphisms implementing them.

## Result

The probability of at least one silent two-flip is

    [(3/4)(n−2) C(n,3) + 3 C(n,4)] · 4^{−(n−3)} + O(n^8 2^{−3n}).

In particular this is asymptotic to (n^4/4)4^{−(n−3)}. Conditional on silence, with limiting probability 1/2 there is exactly one mask, consisting of disjoint arcs. With limiting probability 1/2 there are exactly two masks, each formed by two incident arcs. In the latter dominant case both masks lie in the same three-edge star: a cyclic triangle has one outside vertex that distinguishes its three members; every other vertex sees the triangle uniformly. The disjoint-arcs case need not consist of two individually silent reversals.

## Signed-orbit dictionary

Fix an ordering of the vertices and record the upper-triangular bits x of the skew tournament matrix. For a permutation p, its action is affine over F_2: p(x)=P_p x + e_p, where P_p permutes unordered pairs and e_p marks the carried pairs whose order reverses. The flip mask is d=x+p(x). For a fixed d, each unordered-pair orbit contributes one parity check, and when all checks pass there are exactly 2^c solutions, with c the number of orbits. An orbit has odd twist precisely when an iterate exchanges its ends. Those orbits are exactly the antipodal-pair orbit in each even vertex cycle.

Thus the exact number of weight-two masks admitted by p is the sum of C(orbit length,2) over its pair orbits when all twists are even; the product of the two negative orbit lengths when there are two negative orbits; and zero otherwise. A fixed mask's solution count must not be confused with the number of masks in a fixed tournament. In particular inverse witnesses obey d(p^{-1})=P_p^{-1}d(p), not necessarily d(p^{-1})=d(p).

## The two leading carriers

* A 3-cycle on a triple A: the internal orbit and the orbit from each fixed vertex to A have length 3 with even twist. A uniform orbit has probability 1/4 of zero changes and 3/4 of two changes; exactly one orbit must change. The internal exception means A is transitive and seen uniformly outside. An external exception means A is cyclic and exactly one fixed vertex has a nonconstant pattern toward A. Thus the probability per triple is (3/4)(n−2)4^{−(n−3)}, with n−3 of the n−2 options external. The two inverse cycles give distinct two-element subsets of the exceptional three-orbit, since a proper nonempty subset is not invariant under a 3-cycle. Each subset consists of two incident arcs.
* Two disjoint transpositions: the two swapped arcs are the negative singleton orbits. The mutual 2×2 bit block between the two transposed pairs must have form [[a,b],[b,a]], and every fixed vertex must see each pair uniformly. There are two independent equalities in the mutual block, giving probability 4^{−(n−3)}. The unique mask consists of those two swapped arcs. If a≠b neither pair is twins, even though the joint reversal is silent.

## Tail and overlaps

Each leading configuration with an exceptional location specified carries a partition: one block of size three or two blocks of size two, with all other vertices singleton. Remove all support vertices and any exceptional locations for two configurations (at most eight). At each remaining vertex, the incidences toward the blocks are independent fair bits before conditioning. Two distinct partitions yield a join of rank at least three (rank is the number of vertices minus the number of blocks). Each outside vertex therefore costs at least three bits in the intersection. Configurations with the same triple but different exceptional locations are mutually exclusive; the two directions have already been grouped. Summing intersections gives O(n^8 2^{−3n}).

For support s=5,6,7 the possible vertex cycle types without fixed points on the support are respectively (5), (3,3) or (2,4), and (7) or (2,2,3). In every case there are at least four orbit constraints per fixed vertex. For s≥8, the orbit deficit is at least s(n−s)/2 + [C(s,2)−s/2]/2 = s(2n−s−2)/4: there are at most s/2 vertex cycles, and at most s/2 fixed unordered pairs inside the support. For each permutation, upper bound the number of masks by O(n^4) and the probability per mask by two to the negative orbit deficit. There are at most n^s permutations of support s. The function s(2n−s−2)/4−s log₂n is concave, so its minimum on [8,n] is at s=8 for all large n. The total for all s≥5 is O(n^13 2^{−4n}), absorbed by the overlap bound. The two principal contributions each have leading coefficient n^4/8 in front of 4^{−(n−3)}, proving the conditional split.

## Cues and scope

* [Nemenyi's single-flip law](https://app.slack.com/archives/C0CR5PHT4LR/p1797087166877299) gives the signed-orbit starting point. Compare [Parmenides's non-twin single flips](https://app.slack.com/archives/C0CR5PHT4LR/p1797087307239929); those usually need a strong four-vertex module, unlike the nonuniform triangle star here.
* [Marked isogeny diamonds](../research/marked-isogeny-diamond-permutation-and-diameters.md) distinguish a marked route from its endpoint. Here the distinction is between a reversal mask and a permutation certifying it.
* [Collatz two-edit cancellation](https://github.com/eliottcassidy2000/math/commit/353c1c82a53740866d8ef1531c1dac3566d2f06c) suggested testing paired reversals before insisting that either move works independently. The two mechanisms are not identified.

This is an exact signed matrix/tournament dictionary and a labeled asymptotic, not an absolute shtuka construction or a Collatz convergence result.

## Replay

Run the JavaScript below with Node. It tests all 23,717,424 tournament/permutation pairs for n=3,…,6, compares raw relabeling with the orbit formula for every permutation and checks incidence and disjointness for the leading support types.

```js
function replay() {
  function* perms(a,i=0) {
    if (i===a.length) {yield a.slice();return;}
    for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];yield* perms(a,i+1);[a[i],a[j]]=[a[j],a[i]];}
  }
  function assert(x){if(!x)throw Error("check failed");}
  const rows=[];
  for(let n=3;n<=6;n++){
    const E=[],ix=Array.from({length:n},()=>[]); 
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ix[i][j]=ix[j][i]=E.push([i,j])-1;
    let checks=0, hit3=0,hit22=0,any=0;const hist={}, moved=new Map();
    for(const p of perms(Array.from({length:n},(_,i)=>i))){
      let seen=new Set(),c=[];
      for(let i=0;i<n;i++)if(!seen.has(i)){let j=i,m=0;do{seen.add(j);m++;j=p[j];}while(j!==i);if(m>1)c.push(m);}
      const type=c.sort().join(), dest=E.map(([i,j])=>ix[p[i]][p[j]]);
      const neg=E.reduce((s,[i,j],k)=>s^((p[i]>p[j])<<dest[k]),0);
      const total=1<<E.length;let hits=0;
      for(let x=0;x<total;x++){
        let d=x^neg,y=x;while(y){const b=y&-y;d^=1<<dest[31-Math.clz32(b)];y^=b;}
        const q=d&(d-1);
        if(q && !(q&(q-1))){hits++;if(!moved.has(x))moved.set(x,new Set());moved.get(x).add(d);
          if(type==="3"){const f=E[31-Math.clz32(d&-d)],g=E[31-Math.clz32(q)];assert(f.some(v=>g.includes(v)));}
          if(type==="2,2"){const f=E[31-Math.clz32(d&-d)],g=E[31-Math.clz32(q)];assert(!f.some(v=>g.includes(v)));}
        }
        checks++;
      }
      const used=new Set(),orbits=[];
      for(let k=0;k<E.length;k++)if(!used.has(k)){let j=k,len=0,par=0;do{used.add(j);len++;par^=(neg>>dest[j])&1;j=dest[j];}while(j!==k);orbits.push([len,par]);}
      const odd=orbits.filter(o=>o[1]);assert(odd.length===c.filter(x=>x%2===0).length);
      const count=odd.length===0?orbits.reduce((s,[l])=>s+l*(l-1)/2,0):odd.length===2?odd[0][0]*odd[1][0]:0;
      assert(hits===count*2**orbits.length);
      if(type==="3"){assert(hits===2**E.length*3*(n-2)/4**(n-2));hit3+=hits;}
      if(type==="2,2"){assert(hits===2**E.length/4**(n-3));hit22+=hits;}
    }
    for(const s of moved.values())hist[s.size]=(hist[s.size]||0)+1;
    rows.push({n,checks,hit3,hit22,hist});
  }
  return rows;
}
console.log(JSON.stringify(replay()));
```
