# Exact adaptive one-wrong-answer cost for a one-hot cooling query

Use the same N consecutive same-parity height candidates and permitted singleton/adjacent-pair queries as [the clean one-hot problem](https://github.com/eliottcassidy2000/math/blob/a0eac8e95d4af2d2423141c32957877d6ede043b/research/gilbreath-one-hot-nonadaptive-query-exact-budget.md). One answer can be wrong, and a physical probe may be repeated. The exact worst-case adaptive cost is **N for every N≥6**. For N=1,…,5 it is respectively 0,3,5,5,6. Compare the [fixed bank](https://github.com/eliottcassidy2000/math/blob/05e464ff44bef5fd65015a567e60859fc430e1ef/research/weil-gilbreath-one-hot-exact-fault-tolerant-query-budget.md) of ceil(3N/2).

## Lower bounds

Follow the all-negative transcript. A candidate has not been ruled out until it was included in at least two queries, because one negative could be wrong. The transcript cannot use fewer than N−1 queries. If it uses exactly N−1, every query must test a pair, testing each of N−1 eliminated candidates exactly twice and leaving the final candidate untouched. In particular the last queried pair was tested once each beforehand. If that last answer is instead positive, both its candidates remain possible with the lie already spent, and there is no query left. Hence N−1 still fails and the lower bound is N for all N≥2.

For small N use the usual direct sphere count: a state with a candidates that have spent no lie and b candidates that have spent it needs (d+1)a+b distinct remaining transcripts with d reads left. For N=2 and 4 this rules out 2 and 4 reads. For N=3 at budget 4, a singleton's negative branch or a pair's positive branch has (a,b)=(2,1), needing 9 transcripts in 3 reads. For N=5 at budget 5, a negative first answer to any query hits at most two candidates and needs at least 17 transcripts in 4 reads. This gives the stated lower table.

## Upper bounds

An exact finite recursion below verifies attainment at N=2,…,7. Extend an N−2 strategy by treating the two new neighboring candidates as one pair and querying that pair twice. Two negative answers rule out the pair; use the original strategy with the full one-lie allowance. Two positives confine the answer to the pair, and three repetitions of one singleton distinguish its two members. Mixed answers consume the lie for every possible candidate, so a clean adaptive search takes ceil(N/2) further queries. Both 2+3 and 2+ceil(N/2) are at most N for N≥6. Starting at N=6 and 7 then proves the claim for every larger N.

For the small attainments this recursion gives a replayable strategy certificate: return the first s whose two child states succeed, and use that s to read. All possible transcripts under at most one wrong answer are represented by the two disjoint masks a (no mismatch) and b (one mismatch).
```js
function run(N,budget) {
  const F=(1<<N)-1;
  const Q=[...Array.from({length:N},(_,i)=>1<<i),
           ...Array.from({length:N-1},(_,i)=>3<<i)];
  const C=new Uint8Array(F+1), M=new Map();
  for(let i=1;i<=F;i++) C[i]=C[i>>1]+(i&1);
  function can(a,b,d) {
    if(C[a|b]<=1) return true;
    if(!d || (d+1)*C[a]+C[b]>2**d ||
       2*C[a]+C[b]-(a?2:1)>2*d) return false;
    const k=d*(F+1)**2+a*(F+1)+b;
    if(M.has(k)) return M.get(k)>0;
    for(const s of Q)
      if(can(a&~s,(b&~s)|(a&s),d-1) &&
         can(a&s,(b&s)|(a&~s),d-1)) {
        M.set(k,s);
        return true;
      }
    M.set(k,0);
    return false;
  }
  if(!can(F,0,budget)) throw Error(N);
  return M.size;
}
for(const [n,d,c] of [[2,3,4],[3,5,9],[4,5,18],[5,6,22],[6,6,34],[7,7,120]])
  if(run(n,d)!==c) throw Error(n);
```
The second pruning rule is just counting inclusions remaining down the all-negative path. With no mismatch a candidate needs two, and with one mismatch it needs one, except that at most one candidate may be left at the end.

The three older research lenses are [exact vs noisy reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) (the lie count stays named), [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) (the final paired query has two compatible witnesses), and [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) (queries here are repeated on one unchanged state). This is not a no-reread theorem or an assertion about available prime gaps.
