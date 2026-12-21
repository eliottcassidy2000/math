# Which optimal Selfridge rectangle banks also attain the feedback optimum?

2026-12-21. Uses the [all-distance K4 color count](https://github.com/eliottcassidy2000/math/blob/e153c5eb5cf89db0e310362451035b90f19a2d7e/research/selfridge-optimal-rectangle-banks-k4-double-edge-coloring.md), [Gauss's six-attempt sharp adaptive budget](https://github.com/eliottcassidy2000/math/blob/22529b861cb85af45e4d0289865697a55bb033da/research/gauss-selfridge-alias-pool-rectangles-sharp-fault-budget.md), and Euler's clean bank. A physical bank is fixed in advance; the algorithm may choose which of its unused rectangles to read next, based on earlier replies. One wrong report; optionally one flagged erasure. The target remains cover versus noncover, not alias identification.

The only logical information of an optimal rectangle is its pair of rows. Every alias is a union of row signatures, and the permitted columns hit every signature on a touched row. Thus each physical bank with opposite multiplicities (a,b,c), a+b+c=D, is identical for this feedback task to a multiset of six row pairs in counts (a,a,b,b,c,c).

**Exact results:**
- D=3 (six fixed rectangles): pure profiles (3,0,0) and permutations attain five adaptive attempts; every mixed profile requires all six in the worst case. Of 387648 optimal physical banks, 103680 attain five.
- D=4 (eight fixed rectangles): with one lie but no erasure, five attempts suffice precisely when at least one multiplicity vanishes (69120 banks); all three nonzero require six (14400 banks).
- D=4 with one lie and one erasure: six attempts suffice precisely for pure profiles (4,0,0) and permutations (20160 physical banks); every mixed profile needs seven (63360 banks). All pure banks also realize the explicit repeated-shore strategy; no need for columns to be shared.

For D=3 the characterization has a short direct lower proof. A five-read path omits one rectangle from the fixed degree-three row multigraph. If the transcript contains exactly one positive answer, the omitted rectangle must avoid both rows of the positive rectangle: otherwise a one-row alias at their intersection has only two positive reads, one coinciding with the report, hence distance one. On the all-zero branch, consider the last queried rectangle from each active opposite-pair type. If its answer were positive, a disjoint rectangle of the same type must remain unqueried, so the zero branch must reserve at least one rectangle from each used type. Only one can be reserved among six. Thus pure is necessary and sufficient.

For all D=4 profiles we give an exact finite minimax replay (tiny state space, no search over columns or physical banks). Z and O are the candidate bitsets consistent with zero and exactly one lies already spent; E is remaining erasure allowance. For a logical query with true-one mask V, the reply y has agreement mask A=V or complement(V); update Z'=Z∩A, O'=(O∩A)∪(Z\A). Erasure preserves both sets. Return zero steps when one answer class is absent and infinite when no query can distinguish. The Bellman rule minimizes over the six available row pair types, and maximizes over the possible reply branches; this is exactly the decision-tree optimum by induction on remaining copies. The following full-29-alias replay is self-contained.

```js
const P=[3,5,7,13,19,37,73],K=[],T=[[5,11,8,6,72],[3,11,11,6,9]];
for(const R of T)for(let a=0;a<3;a++)for(let b=0;b<5;b++){
 const r=[a,b,...R];if(P.every((p,i)=>78557%p===r[i]))continue;K.push(r)
}
const pow=P.map(p=>Array.from({length:36},(_,i)=>Number(2n**BigInt(i)%BigInt(p))));
const sets=[0,...K.map(r=>Array.from({length:36},(_,i)=>i)
 .filter(i=>P.every((p,j)=>(pow[j][i]*r[j]+1)%p!==0))
 .reduce((a,i)=>a|1<<(i%4),0))];
const pairs=[[0,1],[2,3],[0,2],[1,3],[0,3],[1,2]], ALL=(1<<30)-1;
const V=pairs.map(([a,b])=>sets.reduce((x,s,i)=>x|(+!!(s&((1<<a)|(1<<b)))<<i),0));
function optimal(cs,erases){
 const memo=new Map();
 function go(cnt,Z,O,E){
  if(!((Z|O)&1)||!((Z|O)&(ALL^1)))return 0;
  const key=cnt.join('')+'|'+Z+'|'+O+'|'+E;
  if(memo.has(key))return memo.get(key);
  let best=Infinity;
  for(let i=0;i<6;i++)if(cnt[i]){
   let C=cnt.slice();C[i]--;let worst=0;
   for(let y=0;y<2;y++){let A=y?V[i]:ALL^V[i];
    worst=Math.max(worst,go(C,Z&A,(O&A)|(Z&(ALL^A)),E));}
   if(E)worst=Math.max(worst,go(C,Z,O,E-1));
   best=Math.min(best,1+worst);
  }
  memo.set(key,best);return best;
 }
 return go(cs,ALL,0,erases)
}
for(let d=3;d<=4;d++)for(let a=0;a<=d;a++)for(let b=0;b<=d-a;b++){
 let c=d-a-b,k=[a,b,c].filter(Boolean).length,cs=[a,a,b,b,c,c];
 const expected=d===3?(k===1?5:6):(k<=2?5:6);
 const erased=d===3?Infinity:(k===1?6:7);
 if(optimal(cs,0)!==expected||optimal(cs,1)!==erased)throw Error("profile");
}
```
These values classify all equality-sized fixed banks; more flexible physical read choices outside the assigned bank are a separate design problem. The exact two-color count from the companion theorem then makes the optimal feedback physical-bank census immediate. The result ties together the old matching/slab register, the K4 opposition taxonomy, and the minimum-loss profile rather than conflating report count with raw phase reuse.
