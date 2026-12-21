# Minimum unindexed witness banks by min-plus rank-set transport

Extend the independently proved [11-witness lower bound](https://github.com/eliottcassidy2000/math/blob/2715d131ebb6e1fe75bc27816d2327284e050a55/research/gilbreath-peak-unindexed-eleven-global-minimum.md). Instead of enumerating missing-prime masks across increasing paths, scan the candidate values in increasing order. The hidden register is the set of all reachable counts of chosen values. The fixed parity word and the outer forced endpoints are the only indexed raw data.

If B_c marks positions in the fixed word having candidate c's parity, then from count-mask M, an optional candidate gives M ∪ ((M∩B_c)<<1). A required unindexed witness gives (M∩B_c)<<1. At any scan position keep only the cheapest witness bank reaching each mask. Exact induction: a mask records every and only legal subsequence length after scanning that prefix. Future updates depend only on the mask. The final count bit decides if a completion remains. For a fixed forbidden rank assignment, split at that rank: left and right completions are independent once that value is fixed, so minimum rejection cost is the smaller one-sided cost. The costly 14957573 assignment has no eligible intermediate witness on its left; on the right the 33-candidate, 23-rank instance needs just 153 subset states at peak and gives the same sharp 11 cost as the missing-mask proof.

## Recognizing the correct rank rather than rejecting one assignment

Maintain two masks G,H (paths which have not violated the named target vs paths that have). For a candidate whose value is forbidden at one distinguished rank, divert the transition consuming that rank from G to H. Other transitions remain in their old flag. Optional candidates preserve the old masks in addition to taking the transitions; mandatory candidates omit the old masks. The actual tape guarantees at least one accepted good path when all selected witness values are actual primes. At the end require the full count in G and not H. Min-plus shortest-path recursion over (G,H) gives the exact minimum over every possible witness bank.

On the forced block ranks968183..968209, the actual rank968185 value is14957633. Forbid subsets of rivals A=14957573, B=14957581, C=14957653. Exact costs:
- A: 11 (peak 446 states)
- B: 5 (peak 450 states)
- A+B: 11 (peak 446 states)
- C: 2 (peak 645 states)
- A+C: 12 (peak 617 states)
- B+C: 6 (peak 615 states)
- A+B+C: 12 (peak 617 states)

Hence **12 unindexed prime witnesses** are necessary and sufficient to force the actual named rank, rather than just 11 to reject the expensive assignment. The full optimization has 617 states at peak and 376 final. One sharp bank is:
14957573, 14957633, 14957653, 14957681, 14957729, 14957737, 14957771, 14957863, 14957947, 14958019, 14958049, 14958061

The forced exterior ranks make outside witnesses redundant. This is not a lower bound for another objective such as peak width of a fold, nor for adaptive indexed-bit queries.

## Self-contained integer replay
The word below is the literal indexed mod4 word, encoded as (p>>1)&1. The candidates are all odd values between the forced endpoints surviving wheel2909, and the witness menu consists of actual interior primes. These are the finite fixture, not a claimed inference of the indexed word.
```js
const seq=[14957561,14957573,14957581,14957633,14957653,14957681,14957699,14957729,14957737,14957741,14957759,14957771,14957801,14957809,14957821,14957827,14957837,14957849,14957863,14957893,14957897,14957947,14958007,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958131];
const word=[0,0,0,0,0,0,1,0,0,0,1,0,0,1,0,1,0,0,1,0,1,0,1,1,1];
const truth=new Set([14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127]);
const rivals=[14957573,14957581,14957653], T=1n<<1n,N=word.length;
const B=[0n,0n];for(let k=0;k<N;k++)B[word[k]]|=1n<<BigInt(k);
function opt(forbid){
 let M=new Map([["1,0",{g:1n,b:0n,cost:0,w:[]}]]),peak=0;
 for(let x of seq){
  let a=B[(x>>1)&1],next=new Map;
  function add(g,b,cost,w){let key=g+","+b,f=next.get(key);if(!f||f.cost>cost)next.set(key,{g,b,cost,w})}
  for(let o of M.values()){
   let d=forbid.has(x)?(o.g&a&T):0n,g=(o.g&a&~d)<<1n,b=((o.b&a)|d)<<1n;
   add(o.g|g,o.b|b,o.cost,o.w);
   if(truth.has(x))add(g,b,o.cost+1,[...o.w,x]);
  }
  M=next;peak=Math.max(peak,M.size);
 }
 let e=1n<<BigInt(N),ans=[...M.values()].filter(o=>(o.g&e)&&!(o.b&e)).sort((a,b)=>a.cost-b.cost);
 return {peak,final:M.size,cost:ans[0]?.cost,w:ans[0]?.w};
}
for(let mask=1;mask<8;mask++)console.log(mask,opt(new Set(rivals.filter((x,i)=>mask>>i&1))));
```

## Three archive transfers
- [Recamán normalizer inverse pair](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/research/euclid-recaman-normalizer-one-pair-cube-seam.md): distinguish exact symmetry readout from generation; analogously target exclusion does not need full reconstruction.
- [P3×Pn multiset dimension strip automaton](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/04-computation/experiments/s91_f1_local_densities_20261110/bridges/b4_strip_automaton.py): local observable conditions and min-plus transfer replace an exponential bank search. Here the exact sufficient seam is a rank-mask pair rather than two grid columns.
- [Weighted tournament subsequence deck](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/05-knowledge/results/tournament_word_weighted_subsequence_exact_motif_threshold_20261211.md): the old motif test uses increasing subsequences with weighted pattern letters. Here marked physical witnesses constrain increasing subsequences and their cost is minimized by exact transport. This is an explicit common compiler, not an assertion that the two objectives coincide.

## Mixed divisor/prime witnesses: exact Pareto frontier

Euler's [single-composite predecessor](https://github.com/eliottcassidy2000/math/blob/6fb9b29e6f3bea68e0b5cd832eb571d24ae987cf/research/gilbreath-peak-one-composite-predecessor.md) becomes a third transition: for a known composite choose skip-only (G,H) at cost (0,1); a true prime may be include-only at cost (1,0); optional keep-or-include costs (0,0). At each pair of states retain the nondominated cost pairs. This is exact because costs are additive and future actions depend only on these masks. Here factor certificates are:
- 14957561=3307×4523
- 14957581=3433×4357
- 14957699=3547×4217
- 14957741=3167×4723
- 14957827=3163×4729
- 14958131=3733×4007
- 14957801=3517×4253
- 14957837=3581×4177
- 14958007=3527×4241
- 14957759=3067×4877

The full rank recognition Pareto frontier (positive primes, composite factors) is **(12,0),(6,1),(2,2),(0,3)**. The three-factor bank is 14957561, 14957581, 14957741. Rival subset frontiers:
- A: (11,0), (0,1)
- B: (5,0), (0,1)
- A+B: (11,0), (5,1), (0,2)
- C: (2,0), (0,1)
- A+C: (12,0), (2,1), (0,2)
- B+C: (6,0), (2,1), (0,2)
- A+B+C: (12,0), (6,1), (2,2), (0,3)

For complete exact reconstruction of the whole 25-rank block, mark **every** inclusion in the wrong rank as a transition to H; equivalently replace T with the set of rank positions whose true value differs from candidate x. The same recurrence gives the complete frontier:
- (17,0)
- (14,1)
- (11,2)
- (10,3)
- (7,4)
- (5,5)
- (2,6)
- (1,7)
- (0,8)

Only eight composite certificates suffice to reconstruct the entire block with no interior positive primes; eight is also the minimum **total** number of either observation type. The optimum eight-factor list:
14957561, 14957581, 14957741, 14957759, 14957801, 14957837, 14958007, 14958131.
For comparison, whole-block positive-only reconstruction takes 17 witnesses. Two of the ten composite candidates need no standalone factor proof, since the ending word and count jointly rule them out. The largest number of mask-pair states in this full-block run was887. This optimizes reconstruction, not fold width.

Replay using constants from the previous code:
```js
function mixed(forbid,full=false){
 const trueword=[...truth].sort((a,b)=>a-b);
 let M=new Map([["1,0",{g:1n,b:0n,P:[{p:0,c:0,w:[],v:[]}]}]]);
 function put(A,o){
  if(A.some(x=>x.p<=o.p&&x.c<=o.c))return;
  for(let i=A.length-1;i>=0;i--)if(o.p<=A[i].p&&o.c<=A[i].c)A.splice(i,1);
  A.push(o);
 }
 for(let x of seq){
  let a=B[(x>>1)&1],next=new Map;
  function add(g,b,o){
   let key=g+","+b,f=next.get(key);
   if(!f){f={g,b,P:[]};next.set(key,f)}put(f.P,o);
  }
  for(let o of M.values()){
   let badmask=full?~(truth.has(x)?1n<<BigInt(trueword.indexOf(x)):0n):forbid.has(x)?T:0n;
   let d=o.g&a&badmask,g=(o.g&a&~d)<<1n,b=((o.b&a)|d)<<1n;
   for(let q of o.P){
    add(o.g|g,o.b|b,q);
    if(truth.has(x))add(g,b,{p:q.p+1,c:q.c,w:[...q.w,x],v:q.v});
    else add(o.g,o.b,{p:q.p,c:q.c+1,w:q.w,v:[...q.v,x]});
   }
  }
  M=next;
 }
 let e=1n<<BigInt(N),ans=[];
 for(let o of M.values())if((o.g&e)&&!(o.b&e))for(let p of o.P)put(ans,p);
 return ans.sort((a,b)=>a.c-b.c);
}
console.log(mixed(new Set(rivals)));
console.log(mixed(new Set,true));
```

## Exact multiplicities and compulsory witnesses
Each equal-cost pair can carry (count, intersection, union) of banks. Adding a new mark sets its bit in both sets; merging equal costs adds counts, intersects compulsory masks and unions possible masks. Distinct candidate scan histories select distinct banks, so this counting does not overcount paths that match the same witness bank. Dominated cost pairs can be discarded: continuing a cheaper pair with the same future actions would strictly dominate any continuation of the discarded pair.

The exact number of optimal banks for rank recognition, in frontier order (12,0),(6,1),(2,2),(0,3), is **24,4,1,1**. The unique three-factor bank and unique two-plus-two bank are therefore not arbitrary picks. The full-block frontier, ordered by composites0 through8, has multiplicities **2,1,1,4,2,3,1,2,1**. Exactly **four** minimum-total eight-check reconstruction banks exist across the last three points (2,6),(1,7),(0,8). The pure-factor optimum is unique.

Compulsory mark sets (positive or composite according to actual primality):
- Rank (12,0), count 24: 14957573, 14957633, 14957653, 14957681, 14957729, 14957737
- Rank (6,1), count 4: 14957633, 14957653, 14957681, 14957729, 14957737
- Rank (2,2), count 1: 14957561, 14957573, 14957581, 14957633
- Rank (0,3), count 1: 14957561, 14957581, 14957741
- Full (17,0), count 2: 14957573, 14957633, 14957653, 14957681, 14957729, 14957737, 14957771, 14957809, 14957821, 14957849, 14957863, 14957947, 14958019, 14958103, 14958107, 14958127
- Full (14,1), count 1: 14957573, 14957633, 14957653, 14957681, 14957729, 14957737, 14957771, 14957809, 14957821, 14957827, 14957849, 14957947, 14958103, 14958107, 14958127
- Full (11,2), count 1: 14957573, 14957633, 14957653, 14957681, 14957729, 14957737, 14957771, 14957809, 14957821, 14957827, 14957849, 14957947, 14958131
- Full (10,3), count 4: 14957809, 14957821, 14957849
- Full (7,4), count 2: 14957561, 14957581, 14957741, 14957771, 14957809, 14957821, 14957849, 14957947, 14958131
- Full (5,5), count 3: 14957561, 14957581, 14957741, 14957771, 14957947
- Full (2,6), count 1: 14957561, 14957581, 14957741, 14957771, 14957801, 14957837, 14957947, 14958131
- Full (1,7), count 2: 14957561, 14957581, 14957741, 14957801, 14957837, 14958131
- Full (0,8), count 1: 14957561, 14957581, 14957741, 14957759, 14957801, 14957837, 14958007, 14958131

## Fault tolerance: the single-swap graph forces the first layer

Extend Hadamard's [one-erasure 23-check proof](https://github.com/eliottcassidy2000/math/blob/b2d04fe1ea8735956a96795f652cb01cf42bc31c/research/hadamard-gilbreath-full-block-one-erasure-23.js) structurally. Site facts are binary membership of candidate values. Against e erased selected facts, each forbidden completion must disagree with the true tape on at least e+1 selected values. Against t wrong facts and e erasures the necessary separation between the true target and any rival is 2t+e+1 (if allowed to reread no site). This is distinct from arbitrary XOR-coded queries.

Every legal one-swap rival differs in exactly two site facts: delete a true prime p, insert a composite q. Form a bipartite graph with that edge for every legal wrong completion, discarding edges that keep the target rank correct if only target recognition is wanted. With one erasure **both endpoints of every edge are compulsory**. This is a native two-shore incidence graph, not just an aggregate lower bound.

Here full reconstruction has 29 edges covering 22 vertices; target-only has 12 edges covering nine vertices. Target-only's nine vertices form its unique optimal erasure bank (direct residual check below). For full reconstruction, selecting the 22 forced vertices leaves exactly two compatible wrong tapes at disagreement count1 and none at count0:
- changed sites {14957801,14957827,14957863,14957893};
- changed sites {14957801,14957827,14957863,14957897}.

The only shared remaining repairs are 14957827 (composite) and 14957863 (prime). Hence both 23-check banks arise from a single binary choice after the graph-forced register. This proves the two optimal banks without enumerating all 2^35 selected collections.

More strongly, each of the three rival assignments has a legal one-swap tape: changing sites (14957561,14957633), (14957581,14957633), or (14957741,14957573), respectively. Therefore **two erasures or one wrong site fact are impossible to tolerate** for exact rank recognition or full block reconstruction, even if every one of the 35 site facts is read, even adaptively without reread. Two Hamming balls of radius one intersect on the two swapped sites; all other site values agree. This obstruction does not apply to re-encoded XOR observations or repeated physical reads.

Replay from constants seq,word,truth in prior section:
```js
const correct=[...truth].sort((a,b)=>a-b);
const edges=[],targetEdges=[];
for(const p of correct)for(const q of seq.filter(x=>!truth.has(x))){
 const a=correct.filter(x=>x!==p).concat(q).sort((a,b)=>a-b);
 if(a.every((x,i)=>((x>>1)&1)===word[i])){
  edges.push([p,q]);if(a[1]!==correct[1])targetEdges.push([p,q]);
 }
}
function remaining(E,targetOnly){
 const F=new Set(E.flat()),out=[];
 function go(i,k,c,changes,wrong){
  if(c>1||k>word.length||k+seq.length-i<word.length)return;
  if(i===seq.length){if(k===word.length&&changes.length&&(!targetOnly||wrong))out.push({changes,c});return}
  let x=seq[i],p=truth.has(x),m=F.has(x);
  go(i+1,k,c+Number(p&&m),p?[...changes,x]:changes,wrong);
  if(k<word.length&&word[k]===((x>>1)&1))go(i+1,k+1,c+Number(!p&&m),!p?[...changes,x]:changes,wrong||(k===1&&x!==correct[1]));
 }
 go(0,0,0,[],false);return {forced:[...F],remaining:out};
}
console.log(remaining(edges,false));console.log(remaining(targetEdges,true));
```
