# The balanced triangle grows to a cycle: exact width and depth of grouped cleanup

**Proved for any nontrivial finite label group.** A fixed prefix consists of group-valued pair comparisons with repeats allowed. There are at most t≥1 false answers. The prefix's comparison multigraph has minimum cut at least 2t. A suffix may adapt and query any set of at most r≥2 vertices, receiving their complete local orbit up to simultaneous left multiplication. This is a pair-prefix theorem, not a claim about arbitrary grouped prefixes or raw sum coefficients.

Call a partition of the vertices into k≥3 nonempty parts a **balanced quotient cycle** if the only interpart prefix comparisons run between cyclic neighbors, and each consecutive interface has total multiplicity exactly t. Internal comparisons are unrestricted.

**An h-report adaptive suffix of width r always suffices, for h≥1, if and only if the prefix has no balanced quotient cycle with more than r^h parts.** In particular, one final grouped report needs one slot per part of the largest hostile cycle. A triangle defeats a pair but not a triple. A square genuinely needs four slots in one report; two rounds of pairs can also clean it up. This extends [the balanced triangle test](hardy_balanced_triangle_obstruction_nonabelian_final_pair_20261211.md) and [Gauss's series-class obstruction](gauss_final_read_series_class_budget_20261211.md). It matches the geometric distinction in [Weil's grouped-prefix boundary result](../../research/final-pair-small-distance-grouped-boundary.md) but works with a pair prefix of any graph shape or group alphabet.

## Why an ambiguous transcript has exactly cycle geometry

If two truths remain possible after the fixed prefix, each has used all t lies. For any two candidates their error sets are disjoint and of size t: the prefix distance ≥2t gives equality throughout the triangle inequality. Their relative shifts partition the vertices into two classes. There cannot be three or more classes because each nonempty class has boundary ≥2t and every disagreement edge would then be counted twice, giving distance ≥3t.

Suppose there are k≥3 possible truths, with error sets E₀,…,E_(k−1). For i>0 take a bipartition whose cut is E₀∪E_i (the comparison disagreements of truths 0 and i). Record its side bit for every vertex; this gives each vertex a signature in F₂^(k−1). Along an edge of E₀ the signature difference is the all-ones vector. Along E_i it is the i-th standard unit vector. Every other comparison has zero signature difference.

There must be at least k occupied signatures: their affine span is full because their differences include all k−1 unit vectors. On the other hand, all inter-signature edges belong to the k error sets, with total weight kt. Summing signature-class cuts gives at least 2t times the number of occupied signatures and counts exactly 2kt. So there are exactly k signatures and they are affinely independent. In such a set a given nonzero binary difference is realized by at most one unordered pair; two distinct pairs with the same difference would give a four-point affine relation. The k nonzero edge types listed above are distinct, so each error set is precisely the comparison bundle between one pair of parts. Every part has weighted degree 2t across parts, hence two incident bundles. The quotient is connected, so it is one cycle.

This proof is over F₂ only for the signatures of cuts. It never treats the actual group labels as binary-valued or commutative.

## Exactly what a grouped read can learn

Two possible truths differ across the two bundles bearing their respective faults. Removing those two cycle edges leaves two intervals of parts. These are exactly the two relative-shift classes: connected components of the remaining quotient agree in shift, and crossing either removed edge changes it. In particular a grouped support sees equal local orbits exactly when all its sampled parts lie in one of these two intervals.

A read touching q distinct quotient parts therefore partitions the k candidate fault positions into the q arcs between sampled parts. If it touches no part it says nothing, and if it touches just one part all candidates agree. Representatives inside a part do not increase the information. Choosing q cutpoints can subdivide the whole ring into almost equal arcs; after a first answer, choose q−1 cutpoints inside the current interval plus one at its boundary to subdivide it into nearly equal contiguous groups. With q≤r, the remaining list can be shrunk by a factor r with rounding up at each step. All suffix answers are honest once there are at least two candidates. For two candidates alone a pair separates them. Thus k≤r^h is sufficient.

Conversely, given a balanced quotient cycle of length k, orient it consistently. Give all its reports the identity except in one chosen bundle, where they all say some g≠1. Give every within-part report the identity. Each of the k candidate truths is constant on each part: either all labels equal 1 (the discrepant bundle is false) or put a single step by g^(-1) at a different bundle, so that the ordered product around the cycle is 1. Exactly one whole bundle is false for each truth. No grouped query of width r has more than r possible outcomes on those k truths, and no adaptive decision tree of depth h can separate more than r^h. This yields necessity even if the suffix support has no physical restriction.

For **one** final report under restricted grouped supports, the same proof gives a geometrical replacement: each balanced cycle must admit an allowed support meeting all of its parts; any minimum two-cut must admit an allowed support crossing it. For h>1 the unrestricted theorem uses the ability to place cutpoints. The assumption of prefix minimum cut ≥2t is explicit; with several adaptive queries, a prefix of lower distance can still be repairable by spending some suffix queries on unexhausted lies.

## Exact checks

All 50 pairs of a cycle length 3 through 12 and a nonidentity shift in S₃. The script checks the hostile answers and exactly the number of local orbits under 40,870 distinct supports, plus 6,315 interval splits with widths two through four. The affine-signature argument above supplies the unrestricted finite-graph theorem, not a finite extrapolation from cycles.

```js
const I=[0,1,2], G=[[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const comp=(a,b)=>b.map(i=>a[i]), inv=a=>I.map(j=>a.indexOf(j));
const rel=(a,b)=>comp(inv(a),b).join('');
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let banks=0, probes=0, windows=0;
for(let k=3;k<=12;k++)for(const g of G){
 const states=Array.from({length:k},(_,bad)=>Array.from({length:k},(_,i)=>i<=bad?I:inv(g)));
 const tag=(state,R)=>R.map(i=>rel(state[R[0]],state[i])).join('/');
 for(let bad=0;bad<k;bad++)for(let i=0;i<k;i++){
  const got=rel(states[bad][i],states[bad][(i+1)%k]), want=(i===k-1?g:I).join('');
  if((got!==want)!==(i===bad))throw Error('wrong hostile transcript');
 }
 for(let S=1;S<(1<<k);S++){
  const R=Array.from({length:k},(_,i)=>i).filter(i=>S&(1<<i)), q=new Set(states.map(a=>tag(a,R)));
  if(q.size!==pop(S))throw Error('not one outcome per arc');
  probes++;
 }
 for(let a=0;a<k;a++)for(let len=2;len<k;len++)for(let r=2;r<=Math.min(4,len);r++){
  const split=Array.from({length:r},(_,j)=>(a+Math.floor(j*len/r))%k);
  const got=new Map();
  for(let j=0;j<len;j++){
   const ans=tag(states[(a+j)%k],split);
   if(!got.has(ans))got.set(ans,[]);got.get(ans).push(j);
  }
  if(got.size!==r||[...got.values()].some(J=>J.length>Math.ceil(len/r)||J.at(-1)-J[0]+1!==J.length))throw Error('wrong bisection');
  windows++;
 }
 banks++;
}
console.log({banks,probes,windows});
```
