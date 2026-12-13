# A greater-than-1.4694 lower bound for exact cut-history queries

For a uniform marked physical complement line, any zero-error decision procedure that outputs both disappearance histories uses at least **1.4694096553 n − O(1)** binary chord queries in expectation. This applies even with arbitrary adaptive interleaving of spans and even if the two output histories are unordered. It strengthens [Ramanujan's 1.334144… pivotal-bit lower bound](https://github.com/eliottcassidy2000/math/blob/8fecf8ec3dc124d0b44f77a60c65f975dc74b4bb/05-knowledge/results/ramanujan_metagraph_cut_queries_pivotal_lower_and_blue_concentration_20261213.md). The first two group sizes agree with [Hadamard's concurrent single/pair calculation](https://github.com/eliottcassidy2000/math/blob/a523fea9ce2ab1469493c50ef57463fc626658d4/research/tournament_cut_history_local_decision_tree_lower_20261213.md), and the larger groups strengthen the [independent finite-window lower bound](https://github.com/eliottcassidy2000/math/blob/3a99c1d8d536a23efae8b8d930c2bdf9252aefe1/research/littlewood_tournament_cut_history_query_optimum_span_factorization_20261213.md). It does not claim an optimal schedule or lower bound for reading the different interval-flux observable.

## 1. Independent local decision problems after the first shell

In the bulk, a cut survives at one end through span two precisely when two adjacent span-two bits agree. These equality indicators are iid fair bits: on a finite string, its first bit plus all adjacent XORs is a bijective binary coordinate system. Call a surviving cut awake. Once all span-two bits are given, the colors for the awake cuts are known.

At span three the next status of an awake cut is an OR: did any of its three crossing span-three chord bits disagree with its already-known color? Group awake cuts by connecting cuts at distance one or two. The groups have disjoint banks of span-three bits. A group with k awake cuts has successive gaps g_i∈{1,2}; write s=Σg_i. Its first cut is at a fixed site with probability 2^(−s−5) for this gap word: specify the awake indicators from two sites before its first cut to two after its last. For gap one the required OR color stays the same; for gap two it reverses, because the skipped adjacency is a disagreement.

For each group, condition on the full span-two string and then grant *all information outside the group's bank* to the reader. That information is independent of the group's fair unknown bits. With outside bits fixed, any history reader must decide this group's vector of ORs. Indeed the span-two data distinguish the two ends on the first cut, which also resolves any ordering of the output. The induced algorithm is an exact decision tree in the group's variables. Its expected number of bank queries is at least the optimal cost of that local OR-vector tree. This lower bound applies separately to each disjoint bank and does not assume the reader finishes one span before starting another.

## 2. Charge only the excess over pivotal bits

For a span-three bit, being pivotal for the *full* history is the same as being pivotal for this local OR vector. If changing it changes whether some cut settles at three, the full history changes. If no outcome at three changes, then a cut settled by three no longer observes that bit. Any cut still awake after three has no disagreeing bit at three, so changing a crossing bit would have changed its status at three after all. Thus no compulsory query is counted twice.

At a group, replace the expected pivotal charge by the optimal expected decision-tree cost. The difference is always nonnegative. Compute and sum just groups of up to six awake cuts and seven-cut groups with total gap length at most nine; each local cost is the minimum over one-bit branches of one plus the average optimal continuation cost. A state is terminal precisely when every OR is already witnessed or has been entirely ruled out. The exact excesses per vertex are:
```
k     excess over pivotal count
1     0.03125
2     0.02001953125
3     0.021240234375
4     0.019744873046875
5     0.01708984375
6     0.014923095703125
7*    0.010998249053955078
sum   0.135265827178955078125
```
For example an isolated awake cut appears with probability 1/32. Its OR-of-three optimal cost is 7/4, while it has only 3/4 pivotal bits in expectation. It alone accounts for the first row.

Using only the first five terms of the prior pivotal series (spans 2 through 6), the lower coefficient is exactly
```
1 + 39/128 + 1853/65536 + 311251/268435456 + 98040103/2^42
  + 0.135265827178955078125
= 1.469409655381014…
```
The omitted groups and pivotal charges are nonnegative. All group words counted above have bounded width, so dropping sites near the ends costs only O(1). For known blue reflection the analogous argument on orbit representatives away from the center and ends gives at least half the coefficient, since the local bank law and independence of those orbit variables are unchanged.

## Exact replay

The decision-tree costs and sums below are exactly representable dyadics at these sizes. Only variables in currently undetermined ORs can help; querying any other still-independent variable cannot reduce the cost of deciding them.

```js
const replay=()=>{

function component(gaps) {
  const t=[0], col=[1];
  for(const g of gaps){t.push(t.at(-1)+g);col.push(col.at(-1)^(g-1));}
  const N=t.at(-1)+3, K=1<<N, full=K-1;
  const bank=t.map(i=>7<<i);
  const power=Array.from({length:N},(_,j)=>3**j);
  const memo=new Float64Array(3**N);memo.fill(-1);
  function rec(mask,bits,code) {
    if(memo[code]>=0)return memo[code];
    let pending=0;
    for(let i=0;i<bank.length;i++){
      const B=bank[i], sat=col[i]?bits:(mask^bits);
      if(!(sat&B))pending|=B&~mask;
    }
    if(!pending)return memo[code]=0;
    let best=N;
    while(pending){
      const a=pending&-pending,j=31-Math.clz32(a);
      pending^=a;
      best=Math.min(best,1+(rec(mask|a,bits,code+power[j])+rec(mask|a,bits|a,code+2*power[j]))/2);
    }
    return memo[code]=best;
  }
  function out(bits){let r=0;for(let i=0;i<bank.length;i++)if(bank[i]&(col[i]?bits:full^bits))r|=1<<i;return r;}
  let piv=0;
  const vals=Array.from({length:K},(_,b)=>out(b));
  for(let b=0;b<K;b++)for(let j=0;j<N;j++)if(vals[b]!==vals[b^(1<<j)])piv++;
  return [rec(0,0,0),piv/K];
}
function compute(depth){let cumul=0;const steps=[];for(let k=1;k<=depth;k++){
  let delta=0,cost=0,piv=0;
  for(let b=0;b<1<<(k-1);b++){
    const g=Array.from({length:k-1},(_,i)=>1+(b>>i&1)),s=g.reduce((a,b)=>a+b,0);
    if(k===7&&s>9)continue;const [c,p]=component(g),w=2**(-s-5);
    delta+=w*(c-p);cost+=w*c;piv+=w*p;
  }
  cumul+=delta;steps.push([k,delta,cumul,cost,piv]);
}return steps;}

return compute(7);
};
const rows=replay();
if(rows.length!==7||rows.at(-1)[2]!==0.135265827178955078125)throw Error('certificate failed');
console.log(rows);
```

## Archive draws

- [October adaptive Giuga completion](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/adaptive_giuga_completion_20261014g.md) keeps unfinished obligations rather than insisting that each prefix already pass; here known partial ORs stay in the decision state until witnessed or ruled out.
- [September formal cycle-defect audit](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/overnight4_20260906_no3line_cycle_defect_audit.md) separates literal disjoint components before adding local coefficients; here this is exactly what permits adding independent bank lower bounds.
- [October coverage-tail and norm-19 packet](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/golden_tail_idoneal_20261017c.md) prices rare defects without proving they are absent; here large components are dropped only from a nonnegative lower-bound correction.
