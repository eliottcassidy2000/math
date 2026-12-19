# One-hot cooling with one lie: the adaptive budget stays N without rereads

The [adaptive reread theorem](https://github.com/eliottcassidy2000/math/blob/499ca133bb4fdf524fd1f505d502b6b568870497/research/weil-gilbreath-one-hot-adaptive-one-lie-exact-budget.md) also holds if each physical half-gap can be queried only once: **N reads are necessary and sufficient for N≥6** same-parity candidate heights. The strategy below never repeats even a singleton subset. This is the synthetic unchanged-row oracle; no assumption that real prime gaps can be selected.

Use candidates 1,…,N. Queries can hit one named candidate or an adjacent pair. A candidate is fresh when its truthful transcript has no mismatches, and spent when it has one. The all-negative branch needs at least N−1 pair queries by inclusion counting. Equality would leave one candidate fresh and include each other candidate exactly twice. If the last query then returns yes instead, both members of its pair survive, since that was their second inclusion. Thus N−1 never suffices.

## Scan the prefix and stop on the first yes

Query (1,2),(2,3),…,(N−5,N−4), stopping on the first yes. If the first yes is at (i,i+1), i≥2, its only fresh candidate is i+1; the spent candidates are i and i+2,…,N. Test the singleton i+1. A yes solves the problem; a no leaves the contiguous interval i,…,N with all lies spent. Its only unavailable internal pair is (i,i+1), and the queried singleton i+1 need not be used again. Use disjoint pairs starting at i+1, reserving i as a singleton and any other unpaired terminal candidate; finish with at most one singleton comparison between the two uncovered candidates. A positive pair can be split with its unused singleton. This uses at most ceil((N−i+1)/2) additional truthful reads, so the total is at most N.

If the first yes is at (1,2), test (2,3). A yes leaves only 2 fresh, with 1 and 3 spent. Query singleton 2; a no leaves three spent candidates, separable by at most two further singletons. A no on (2,3) leaves only 1 fresh and 2,4,…,N spent. Query singleton 1 and on a no pair the suffix 4,…,N. Leave the two isolated ends and any unmatched suffix vertex to finish by singleton tests; the used singleton 1 can be inferred last. This needs at most ceil((N−1)/2) truthful reads after these three initial reads, again at most N in total.

## Complete the all-negative tail with a fixed finite strategy

After the N−5 negative prefix edge reads, the remaining candidates are the spent singleton 1, the spent left endpoint of a consecutive block of five, and its four fresh right neighbors. The block's internal four edges and all six singletons are unused. There are five probes left. The following exhaustively checks both children in a finite branching tree; the memoized first successful query constructs a strategy. The masks label the singleton 1 and the block 2,…,6.
```js
const Q=[1,2,4,8,16,32,6,12,24,48], M=new Map();
function can(a,b,d,u){
  if(((a|b)&((a|b)-1))===0)return true;
  if(!d)return false;
  const k=[a,b,d,u].join();if(M.has(k))return M.get(k)>=0;
  for(let j=0;j<Q.length;j++)if(!(u>>j&1)){
    const s=Q[j],v=u|1<<j;
    if(can(a&~s,(b&~s)|(a&s),d-1,v)&&
       can(a&s,(b&s)|(a&~s),d-1,v)){M.set(k,j);return true;}
  }
  M.set(k,-1);return false;
}
if(!can(60,3,5,0)||M.size!==577)throw Error("tail certificate");
```
All heads lift the same finite tail, so the strategy is uniform, not an extrapolation from finite N. An independent whole-tree search matches budgets 0,3,5,5,6 at N=1,…,5 and N at N=6,…,15 (physical endpoint singleton alternatives were permitted in that replay). For N=1 no probe is needed.
