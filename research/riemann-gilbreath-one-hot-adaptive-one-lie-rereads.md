# Adaptive one-hot recovery with one lie: exactly N reads from six candidates on

Take the one-hot height model of [Weil's reread result](https://github.com/eliottcassidy2000/math/blob/05e464ff44bef5fd65015a567e60859fc430e1ef/research/weil-gilbreath-one-hot-exact-fault-tolerant-query-budget.md). The N candidate heights are consecutive within a parity class. A query tests membership in a singleton or two neighboring candidates; physical probes can be reread. At most one binary reply is false. The exact worst-case adaptive complexity is N for every N≥6, and 3,5,5,6 at N=2,3,4,5. The fixed bank instead requires ceil(3N/2), so feedback changes the leading cost.

**Lower bound.** Suppose a budget of N−1 worked, and examine the branch after N−3 negative replies. Let a candidates still have no discrepancy and b have exactly one. Initially 2N units of residual capacity were present, and each reply removed at most two units (one per tested candidate). Thus 2a+b≥6. But only two replies remain: every clean candidate must have three possible transcripts (truth and a lie in either of the two positions), and every spent candidate one. Distinct candidates need disjoint transcripts, so 3a+b≤4. Contradiction. Branch infeasibility cannot intervene before N−3 replies, by the same capacity bound.

**Induction once N=6 and N=7 are established.** Ask twice whether the target is in the first adjacent pair. Two no answers eliminate the pair; solve the suffix of N−2 at cost at most N−2. Two yes answers localize to the pair; three repeats of a singleton suffice. If the answers disagree, the lie has been spent. A third pair read decides membership; if outside, noiseless pair tests can find the target in at most ceil((N−2)/2) more reads, and if inside use a singleton. These costs are at most N for N≥8.

**Small exact bases (a self-contained certificate).** The disjoint masks a,b encode zero or one incompatibilities. Below go(a,b,d) decides whether d remaining reads suffice, by exploring both replies for every legal probe. A query preserving the whole state on one reply can never improve the worst-case bound, so is omitted. The base table includes both lower and upper checks.

```js
for (const [n,want] of [[2,3],[3,5],[4,5],[5,6],[6,6],[7,7]]) {
  const Q=[], memo=new Map();
  for(let i=0;i<n;i++){Q.push(1<<i);if(i+1<n)Q.push(3<<i)}
  function go(a,b,d){
    const u=a|b;
    if((u&(u-1))===0)return true;
    if(!d)return false;
    const k=[a,b,d].join();
    if(memo.has(k))return memo.get(k);
    for(const q of Q){
      const a1=a&q,b1=(b&q)|(a&~q),a0=a&~q,b0=(b&~q)|(a&q);
      if((a1===a&&b1===b)||(a0===a&&b0===b))continue;
      if(go(a1,b1,d-1)&&go(a0,b0,d-1)){memo.set(k,true);return true}
    }
    memo.set(k,false);return false;
  }
  if(!go((1<<n)-1,0,want)||go((1<<n)-1,0,want-1))throw Error([n,want]);
}
```

The state-capacity inequality counts how many negative comparisons can reach a candidate; the transcript inequality counts how many answers can still distinguish that candidate after the negatives. These different ledgers are why the fit is exact. Compare the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), which keeps physical read availability apart from the fault count. This is a controlled read model, not a number-theoretic law about actual prime queries.
