# A balanced triangle is the exact obstruction to one final group-valued pair read

**Proved for every nontrivial group, with a fixed prefix and at most one adaptive pair left.** Labels x_v lie in a group G up to multiplying all labels on the left by one element. An oriented pair read (u,v) returns x_u^(-1)x_v. Let t≥1 be the total number of adversarial false reports permitted, and represent the fixed prefix by a weighted multigraph (multiplicity is the number of reads). The last pair may even be unrestricted; optionally restrict it to a physical graph containing the prefix edges.

The prefix can always be finished with at most one pair if and only if:

1. Every nontrivial cut has weight at least 2t.
2. The vertices cannot be partitioned into three nonempty parts A,B,C with
```
   weight(A,B) = weight(B,C) = weight(C,A) = t.
```

Thus the one-final-pair criterion depends on the graph, not on commutativity or on the size of the report alphabet. This extends [Gauss's binary sum-free minimum-cut criterion](gauss_final_read_series_class_budget_20261211.md). It covers and explains the no-tie minimum-cut constructions of [Fermat](fermat_group_pair_multiple_lies_last_only_exact_20261211.md) and the [series-class reports](https://app.slack.com/archives/C0CR5PHT4LR/p1797018140629209), without changing their physical query constraints.

## Pairwise feasibility and the three-region collapse

For two possible truths x,y, a prefix report agrees exactly when the two relative left shifts y_v x_v^(-1) at its endpoints agree. Thus the graph min cut is the code distance: any nontrivial relative partition has at least one cut worth of disagreement, and two shifts realize every cut. If a cut has weight at most 2t−1, two truths can explain one transcript using at most t and t−1 lies. The latter can imitate the other on the final query, so condition 1 is necessary.

Now suppose condition 1 holds and at least three candidates survive. Every pair is at distance exactly 2t, has spent its full t lies, and its two error sets are disjoint. A pair with three or more relative shift classes would disagree on at least 3t edges, by summing minimum cut weights of its classes, so there are exactly two shift classes for each pair. Write the three pairwise disagreement supports as δS, δT and δU, cuts of weight 2t. Disjointness of the error sets says δU=δS △ δT.

Partition the vertices according to membership in S and T. Every edge crossing two of the four refined cells belongs to exactly two of δS, δT and δ(S△T). Its total weight is therefore 3t across the refined cells. If all four cells were nonempty, their cut weights would sum to at least 8t, whereas they sum to 6t. Exactly three cells are nonempty (two would give at most one nonzero cut). They form A,B,C and their individual cut weights are the three original weights 2t. Solving these three equations gives t between each pair. This is also the graph-theoretic equivalence with the binary sum-free condition.

If condition 2 holds, at most two candidates survive. If two, neither has a lie left, and a pair on which they disagree decides them. Some such pair is already in the prefix, since their distance is 2t>0. A unique candidate needs no additional read.

## Hostile transcript works in any group, even one without an involution

Conversely suppose a balanced A,B,C exists. Fix any g≠1. Let truth x be identically 1, let y be g on A and 1 elsewhere, and let z be g^(-1) on B and 1 elsewhere. On an oriented A-to-B pair, y and z both return g^(-1), while x returns 1. Across A,C only y can differ from x, and across B,C only z. Within a part all three agree. Use the majority of the three on every prefix pair. The error supports are respectively the A–B, A–C and B–C edge sets, each of weight t. **Every** possible final pair, including one absent from the physical graph and the prefix, has at most two outcomes on these three fully viable truths. The inversion on B is essential for an arbitrary group; it replaces the binary involution.

One geometric way to read the result: minimum distance handles the edges between pairs of truths. A weighted quotient triangle is exactly when those three edges fail to separate three truths with one more scalar pair.


## Flagged prefix erasures remove the triangle constraint for free

[Hadamard independently found the group-valued cut criterion](https://github.com/eliottcassidy2000/math/commit/ee6cd5ece3376b34401e130cbc1dc9ac7ce39576). An immediate but useful extension separates false answers from flagged losses. Suppose in addition to t≥1 lies there may be **s≥1 flagged erasures in the fixed prefix**, with the final pair not subject to erasure. Then the exact criterion on the physical prefix is just minimum cut ≥2t+s. With unrestricted pairs the exact total cost including the final pair is ceil((2t+s)c/2)+1 for c≥2 vertices.

Necessity: erase up to s reports from a minimum cut. If it began below 2t+s, the surviving cut has weight at most 2t−1 and the indistinguishability argument applies. For sufficiency, after erasing at most s edges the min cut is still ≥2t. A three-part crossing weight in the original bank is at least ceil(3(2t+s)/2), by adding the three cut boundaries and dividing by two. Its eroded crossing weight is at least 3t+ceil(s/2), which exceeds 3t. Therefore no balanced triangle can remain. Each prefix vertex needs degree 2t+s, giving the cost lower bound. For the matching upper bound, take the [cycle plus antipodal-chord construction](hardy_tetrahedral_raw_distance_edge_cover_law_20261211.md) with d=2t+s on the c labels. It has ceil(dc/2) edges and minimum cut d; for c=2 use d parallel edges. A strategy with no final pair needs full post-erasure distance 2t+1, so cannot do better. This is a guarantee for *prefix* erasures only, and does not invoke grouped or wider reports.

## Exact replay

The script enumerates all 15,625 four-vertex multigraphs with edge multiplicity at most four. Among the 7,375 positive even minimum cuts it checks the balanced-three-part and minimum-cut-XOR conditions coincide. It also checks 9,360 literal hostile assignments over S₃, using every nonidentity shift, including elements of order three and checking unqueried pairs.

```js
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const p3=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const comp=(a,b)=>b.map(i=>a[i]), inv=a=>[0,1,2].map(j=>a.indexOf(j)), rel=(a,b)=>comp(inv(a),b).join('');
let checked=0, eligible=0, triangles=0, witnesses=0;
for(let z=0;z<5**6;z++){
 const W=pairs.map((_,i)=>Math.floor(z/5**i)%5), q=[];
 for(let S=1;S<8;S++){
  let weight=0,support=0;
  pairs.forEach(([i,j],k)=>{if(W[k]&&(((S>>i)^(S>>j))&1)){weight+=W[k];support|=1<<k;}});
  q.push([weight,support]);
 }
 const d=Math.min(...q.map(x=>x[0]));checked++;
 if(d===0||d%2)continue;
 eligible++;const t=d/2,C=new Set(q.filter(x=>x[0]===d).map(x=>x[1]));
 let sumfree=true;for(const a of C)for(const b of C)if(a!==b&&C.has(a^b))sumfree=false;
 let trip=false;
 for(let tag=0;tag<81;tag++){
  const P=[0,1,2,3].map(i=>Math.floor(tag/3**i)%3);
  if(new Set(P).size!==3)continue;
  const w=[0,0,0];
  pairs.forEach(([i,j],k)=>{if(P[i]!==P[j])w[3-P[i]-P[j]]+=W[k];});
  if(!w.every(x=>x===t))continue;
  trip=true;
  for(const g of p3.slice(1)){
   const S=[P.map(()=>p3[0]),P.map(a=>a===0?g:p3[0]),P.map(a=>a===1?inv(g):p3[0])], dist=[0,0,0];
   pairs.forEach(([i,j],k)=>{
    const ans=S.map(a=>rel(a[i],a[j]));
    if(new Set(ans).size>2)throw Error('a pair distinguished all');
    const r=ans.find(v=>ans.filter(w=>w===v).length>=2);
    ans.forEach((v,j)=>{if(v!==r)dist[j]+=W[k];});
   });
   if(!dist.every(x=>x===t))throw Error('wrong error budgets');
   witnesses++;
  }
 }
 if(trip===sumfree)throw Error('conditions disagree');
 if(trip)triangles++;
}
console.log({checked,eligible,triangles,witnesses});
```
