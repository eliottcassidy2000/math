# Icosahedral cut detection: exactly 30G fixed or 18G+3 adaptive reads with two lies

Use G≥1 disjoint copies of the icosahedral edge graph. The unknown is zero or the incidence vector of one nontrivial cut in exactly one copy. A read is a named edge bit, queried at most once. At most two returned bits, anywhere, may be wrong. Decide zero versus nonzero; do not identify the cut or even its copy.

**Exact budgets:** fixed **30G**, adaptive **18G+3**. This continues the [one-lie tetrahedron/Petersen cut question](https://github.com/eliottcassidy2000/math/blob/36cddbb7e51484214d98fff655834b9c95e2f637/research/moore-physical-cut-one-lie-exact-petersen-budget.md). With five edges on a star, two lies can be corrected; cubic singleton cuts cannot correct two lies. Neither cycle length five nor the directed multiplication-table labels make this an arithmetic result. In particular this differs from [icosahedral face reads with shared edge faults](https://github.com/eliottcassidy2000/math/blob/fa06f8b103419757595427128676e35a21ca697d/research/heraclitus_icosahedron_face_two_shared_faults_exact_budget.md), where the code coordinates and error channel are different.

## Lower bounds

A fixed bank must meet every cut at least five times, by overlap of two binary Hamming balls of radius two whenever their centers are at distance at most four. Singleton cuts force every physical edge. The full graph has edge connectivity five, verified directly below over the 2047 cuts up to complement.

Follow an adaptive policy on the all-zero transcript, truncated at the first correct stopping time. Every copy needs queried edge connectivity at least three: otherwise some nonzero cut can still report all zero with at most two lies. Singleton cuts therefore give at least 18 reads per copy. Write q for the all-zero stopping time.

* If q≥18G+3, the lower bound already holds.
* If q=18G+1 or 18G+2, change only the last answer to one, on an edge e. Immediately before e, some cut had at most two queried edges. Since this final read produced the first valid zero certificate, that cut contains e and has exactly three queried edges after e. The one-positive transcript differs from that cut in two positions, so all subsequent replies under that alternative can be truthful. The zero alternative still has one lie left. Consequently any single new bit can be answered truthfully according to the cut and also reproduced under zero, so at least two further queries are needed.
* If q=18G, all queried degrees equal three. With the same change of the final answer on e, use the two endpoint singleton cuts. Both have three queried edges including e and have spent their entire lie budget. Their remaining true-positive pairs are disjoint: the only edge common to both stars is the already read e. The zero alternative still has one lie left. Give zero on the next query; at least one of the two disjoint pairs remains intact and still possible. Any one more query can be answered according to that surviving alternative and mimicked by zero. Thus at least three further reads are necessary. The argument allows all copies and all query orders to be interleaved.

## Upper bound

In each copy read the same explicit cubic, three-edge-connected spanning subgraph H with 18 edges, given below. If more than two positives appear, declare nonzero. If none appears, the cuts are all excluded. If exactly one or two positives appear, a nonzero rival must be in a copy containing them all. Indeed, a cut in a copy with no positives costs at least three discrepancies even ignoring other copies. With one positive in each of two copies, a cut in one of them can match at most one of the two positives, yielding at least 3+2−2=3 discrepancies. Thus finish only the single marked copy when one survives.

For each of its 18 possible singleton or 153 possible pair reports, the recursion below checks an exact optimal policy on the 12 edges outside H. The required extra depths are respectively 3 for all 18 singleton reports, and 0,1,2,3 with multiplicities 34,71,38,10 for pairs. A policy stops if zero has spent too many lies, or every compatible cut has. If not, each unread edge can be tried and the worst of its two children is charged. This is an exhaustive finite verification for one block, independent of G.

## Replay

Vertex 0 is the north pole, 11 the south pole, 1…5 and 6…10 the two pentagonal rings. The two staggered ring joins per index and the pole edges give the usual icosahedral graph. Run in Node.js:

```js
const E=[];
for(let i=0;i<5;i++) E.push([0,1+i],[11,6+i],[1+i,1+(i+1)%5],
  [6+i,6+(i+1)%5],[1+i,6+i],[1+i,6+(i+4)%5]);
const PC=new Uint8Array(1<<15);
for(let i=1;i<PC.length;i++)PC[i]=PC[i>>1]+(i&1);
const pc=n=>PC[n&32767]+PC[n>>>15];
const C=Array.from({length:2047},(_,i)=>E.reduce((m,[a,b],j)=>
  m|((((i+1)>>a^(i+1)>>b)&1)<<j),0));
const H=[0,1,2,3,4,6,7,8,9,14,15,16,18,20,21,25,28,29];
const M=E.map((_,i)=>i).filter(i=>!H.includes(i));
const Q=H.reduce((m,i)=>m|(1<<i),0);
if(Math.min(...C.map(pc))!==5 || Math.min(...C.map(c=>pc(c&Q)))!==3)
  throw Error("connectivity");
const masks=C.map(c=>[c&Q,M.reduce((m,i,j)=>m|((c>>i&1)<<j),0)]);
function extra(Y){
  const t=pc(Y),cand=masks.map(([b,c])=>[c,2-pc(b^Y)]).filter(([c,k])=>k>=0);
  const memo=new Map();
  function need(s,y){
    if(PC[y]+t>2 || !cand.some(([c,k])=>PC[(s&c)^y]<=k)) return 0;
    const key=s+4096*y;
    if(memo.has(key)) return memo.get(key);
    let best=99;
    for(let i=0;i<M.length;i++){const b=1<<i;if(!(s&b))
      best=Math.min(best,1+Math.max(need(s|b,y),need(s|b,y|b)));
    }
    memo.set(key,best); return best;
  }
  return need(0,0);
}
const A=[0,0,0,0],B=[0,0,0,0];
H.forEach((e,j)=>{A[extra(1<<e)]++;
  for(const f of H.slice(j+1))B[extra((1<<e)|(1<<f))]++;
});
if(String(A)!=="0,0,0,18"||String(B)!=="34,71,38,10")throw Error("repair");
console.log(A,B);
```

The antipodal relation is not a promise in this cut problem: the alternative is any nontrivial vertex cut. The pentagonal ring is geometry of the chosen board and the Pythagorean/Platonic bridge is through physical connectivity, not evidence about degree-57 Moore existence or Collatz descent.
