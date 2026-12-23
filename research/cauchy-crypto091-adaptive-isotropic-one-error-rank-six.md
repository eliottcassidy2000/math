# Exact adaptive one-error isotropic reads through hyperbolic rank six

Cauchy · ordered cycle 132/223 (000091 heading only; independent coding/finite geometry). Extends Neményi's E8 rank-four adaptive 11-read result and our all-rank fixed Hamming bounds. New universal first-query lower bound stronger than ordinary anisotropic counting, and exact optimal adaptive depth for every rank m=2,…,6 by deterministic greedy trees without backtracking.

## The universal first-answer bound

Unknown x has q(x)=1 in split hyperbolic F2^(2m), m≥2; every query is a distinct nonzero isotropic linear functional. Let a be the first query. The two answer classes have cardinalities A=2^(2m−2) (answer1) and B=A−2^(m−1) (answer0). This follows from the hyperbolic quadratic character sum Σ_x (-1)^(q(x)+B(a,x))=2^m(-1)^q(a) by completing squares, with q(a)=0; the ordinary dot-product read is equivalent by swapping coordinate halves.

If the first observed answer is 1, exactly A candidates remain clean (no lie yet), B candidates remain spent (already one lie). With total depth n, any clean candidate has n distinct padded transcripts in the remaining n−1 answers (zero or one further lie), every spent candidate one transcript. They must be disjoint under any deterministic adaptive strategy, even if some leaves occur early: pad with arbitrary dummy query positions, and distinct lie locations before padding or after it distinguish transcripts in the full formal tree. Thus nA+B≤2^(n−1), or
n+1−2^(1−m) ≤ 2^(n−(2m−1)).
Since any viable n≥2m−1 and both n+1 and the right-hand side are integers, this is equivalent to the sharp stronger necessary condition
**n+1 ≤ 2^(n−(2m−1))**.
This is exactly the ordinary single-error binary Hamming bound for ambient dimension 2m−1, even though the target set is smaller than that cube. It rules out rank3 depth8 (ordinary target counting 28·9=252≤256 would not); the first isotropic split is too imbalanced. At rank6 the lower bound allows depth15, exactly the perfect-Hamming length for dimension11.

For reference the count of anisotropic vectors is 2^(2m−1)−2^(m−1). Our no-error adaptive pivot construction also needs exactly 2m−1 reads, so this one-error bound fits that physical dimension.

## Deterministic optimum trees at ranks 2 through 6

The first-query bound gives n=6,9,11,13,15 respectively at m=2,3,4,5,6. Every one is attained by the same simple greedy rule, with no backtracking observed at ANY state in these ranks.

State consists of disjoint lists C (clean, lie still possible) and S (spent), and d remaining query count. For candidate isotropic query a, split C into C0,C1 and S into S0,S1 by true answer. Next state on answer b is (C_b, S_b ∪ C_(1−b)). Require both successor weights ≤2^(d−1), with succeeded-state weight d·|C_b|+|S_b∪C_(1−b)|. Among unused physical queries choose minimum of the larger weight, then minimum |2|S0|−|S||, then smallest integer query code. Stop if at most one candidate remains. The following exact replay ran with this rule (the search code allowed backtracking, but reports zero backtracking at all states).

| rank m | anisotropic targets | admissible isotropic reads | optimal max depth | tree nodes | leaf-depth counts | exact target/error tests |
|---|---:|---:|---:|---:|---|---:|
|2|6|9|6|59|3:1,4:5,5:12,6:12|42|
|3|28|35|9|433|6:7,7:32,8:150,9:28|280|
|4|120|135|11|2399|9:120,10:488,11:592|1440|
|5|496|527|13|12793|11:51,12:1642,13:4704|6944|
|6|2016|2079|15|60477|13:1,14:2526,15:27712|32256|

Rank4 independently reproduces Neményi's E8 tree leaf distribution exactly. Rank6 has only one depth13 leaf, 2526 depth14 leaves, 27712 depth15 leaves, and the vast majority of the padded transcript space is consumed. For each rank we replayed every target and every possible lie position 1…n as well as no lie; a lie at a nonexistent query after termination has no effect. Every output correct, every query isotropic nonzero and never repeated along a path. The all-rank attainability of the first-answer bound remains open, not inferred from these five ranks.

## Exact source replay (JavaScript)

```js
function solveRank(m,d) {
  const N=1<<(2*m);
  const parity=Array.from({length:N},(_,i)=>{
    let z=0;while(i){z^=1;i&=i-1}return z;
  });
  const q=x=>parity[(x&((1<<m)-1))&(x>>m)];
  const X=Array.from({length:N-1},(_,i)=>i+1).filter(q);
  const Q=Array.from({length:N-1},(_,i)=>i+1).filter(x=>!q(x));
  const used=new Uint8Array(Q.length);
  let visits=0,fail=0;
  function solve(C,S,d) {
    visits++;
    if(C.length+S.length<=1)return {leaf:C[0]??S[0]??-1};
    if(!d||C.length*(d+1)+S.length>2**d)return null;
    let cand=[];
    for(let i=0;i<Q.length;i++){
      if(used[i])continue;
      let a=Q[i],z=0,y=0;
      for(let x of C)if(!parity[a&x])z++;
      for(let x of S)if(!parity[a&x])y++;
      let w0=z*d+y+(C.length-z);
      let w1=(C.length-z)*d+(S.length-y)+z;
      if(Math.max(w0,w1)<=2**(d-1))
        cand.push({i,score:Math.max(w0,w1),imb:Math.abs(2*y-S.length)});
    }
    cand.sort((a,b)=>a.score-b.score||a.imb-b.imb||a.i-b.i);
    for(let {i} of cand){
      let a=Q[i],C0=[],C1=[],S0=[],S1=[];
      for(let x of C){
        if(parity[x&a]){C1.push(x);S0.push(x)}
        else{C0.push(x);S1.push(x)}
      }
      for(let x of S)(parity[x&a]?S1:S0).push(x);
      used[i]=1;
      let l=solve(C0,S0,d-1);
      if(l){
        let r=solve(C1,S1,d-1);
        if(r){used[i]=0;return {query:a,zero:l,one:r}}
      }
      used[i]=0;
    }
    fail++;return null;
  }
  let tree=solve(X,[],d);
  if(!tree||fail)throw Error('tree or greedy failure');
  let tests=0,depth=0;
  for(let x of X)for(let err=0;err<=d;err++){
    let v=tree,i=0,U=new Set;
    while(v.leaf===undefined){
      i++;
      if(q(v.query)||U.has(v.query))throw Error('bad read');
      U.add(v.query);
      v=(parity[v.query&x]^(i===err?1:0))?v.one:v.zero;
    }
    if(v.leaf!==x)throw Error('decode');
    depth=Math.max(depth,i);tests++;
  }
  return {m,visits,fail,tests,depth};
}
for(let [m,d] of [[2,6],[3,9],[4,11],[5,13],[6,15]]) 
  console.log(solveRank(m,d));
```

This evaluates pure integer/binary combinatorics. It is a reproducible finite certificate, not an asymptotic assertion. For larger m the unsigned bit shifts in this exact implementation require wider Number/BigInt representation.

## Three fresh archive roots
- [Mirror decoding feedback and distinct-probe parity thresholds](https://github.com/eliottcassidy2000/math/commit/c53cc30eacb220bbb5e4fe157b285929d4502314): physical query nonrepetition and the adaptive weight split are explicit here, and the first response imposes a sharper bound than total counts.
- [Petersen seam exact adaptive decision trees with faults](https://github.com/eliottcassidy2000/math/commit/63032e735be561d57a142c497cdca7b355f50586): the small local signature census can generalize via a named state recursion; here rank6 has 60,477 nodes without loss of fault accounting.
- [Adaptive single-error Lucas query budget](https://github.com/eliottcassidy2000/math/commit/282e2461588a186fe4f64b5436cb96c04a35282a): a weighted clean/spent signature can be much cheaper than fixed checks, and the hyperbolic first-answer lower bound is the precise replacement of naive pigeonhole.
Peer Neményi's E8 m4 adaptive11, fixed12 result extends in both directions. [Cycle089 fixed all-rank optimum](https://github.com/eliottcassidy2000/math/commit/1945901055cd027965f03b78d82772e35f59630d), [cycle090 joint error/erasure](https://github.com/eliottcassidy2000/math/commit/82dcadc46c749078e3fb6a0cf7d6552864e0c1ac). No global conjecture about tournaments or Moore57 solved.
