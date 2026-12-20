# The exact-subtotal advantage for row 174 survives any lie budget, but not one erasure

Use the seven-test, 8,388,608-gap fixture and the [two pure same-sign swaps](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md), at cut layers 5417988 and 6957867. This extends [Shannon's one-lie comparison](https://github.com/eliottcassidy2000/math/blob/162b5b312d9cc3be958488154f01e576c14b1847/research/shannon-gilbreath-eight-million-same-sign-two-cut-noisy-sum-separation.md) to arbitrary mixed faults in a large finite range. We certify the actual row against bad rows, as in those sources; no rereads.

For t≥1 and 2t+e+1≤3191, the sharp number of attempts is:

| Instrument | No erasure | e≥1 announced erasures |
|---|---:|---:|
| Any one bit of an interval subtotal | 3t+2 | 3t+2+e |
| Full exact integer subtotal | 3t+1 | 3t+2+e |

At t=0 the sharp count for either instrument is e+2 whenever the anchor supply is at least e+1. Exact sums save precisely one attempt without erasures, even for hundreds of errors; a single allowed erasure removes that saving.

**Reduction.** Call the two shifts A and B. Each marked cut has its true position or its position shifted by −2 half-gap units, and pinning both certifies the entire row by the cited exact fold. All four swap combinations are allowed, with all nonempty switches bad, and on these four tapes *only* the two marked cuts can move. Comparing a mark to a forced cut queries that mark; the unique cross interval returns 0 on the reference and joint switch, and different nonzero results on the two pure switches. Any other physical interval inspects at most one pure switch in the lower model. An arbitrary Boolean function of the cross answer either isolates one pure switch, distinguishes both pure switches but not the joint switch, or does nothing. Neither bit encoding nor an arbitrary choice of other endpoints changes this dichotomy.

### Sharp erasure-free upper bound with exact sums

Read the cross interval first, then read t independent anchored copies of each mark. Normalize the t anchor outputs at each mark to match/mismatch. Write a,b for their mismatch counts, and use δ_W=0 or 1 according as the cross report matches world W. The accumulated lie costs for the reference, A, B, and AB hypotheses are exactly (or safely underestimated by)
```
a+b+δ_0,   t−a+b+δ_A,   t+a−b+δ_B,   2t−a−b+δ_0.
```
Drop worlds above budget. The two pure worlds cannot both survive, since their costs sum to 2t+δ_A+δ_B with δ_A+δ_B≥1. If the reference and AB survive, both have exhausted their lie budget. Choose the mark of the surviving pure switch if any, otherwise either mark. Every remaining bad world moves it. For a surviving pure switch, the reference and that switch have at most t−1 lies remaining **in total**, since their spent costs sum to at least t+1 (the cross values on those two worlds differ). Therefore t fresh anchored queries to that mark separate the reference from every remaining bad world. Maximum 3t+1.

### Binary upper bound, also valid for exact sums when erasures are possible

Get t+1 anchored answers at each mark, skipping erased attempts. On a report that can still come from the reference, reread the *response type* of each disputed slot at a fresh anchor until it agrees once, or the running total goes beyond the reference budget. This needs at most t extra unerased reports, since each initial mismatch spends one reference lie and each extra mismatch spends another. For a bad tape at least t+1 initial tests genuinely mismatch. For each such test there is either an initial lie making it agree or a later lie supplying the required agreement. It cannot pass. This proves the upper bound with distinct physical intervals rather than rereads.

### Lower bounds

Give 2t honest reference replies initially. With exact sums, at most one query can hit both pure witnesses. The total number of hits is at most 2t+1, so one pure witness is still live. Follow that witness for the next t queries, a tail the reference can imitate using t lies. Thus 3t attempts cannot suffice.

For binary tests, take the honest branch through the first 2t+1 replies unless the unique cross bit distinguishes both pure witnesses while both are still live. If this exception does not occur, one pure witness remains live at depth 2t+1: ordinary bits pay at most one incidence each, and if the exceptional-type cross arrived after a witness was eliminated then it already had at least t+1 earlier hits, hence at least t+2 including the cross. Follow the live witness for t more queries. If the exception occurs, flip the cross bit. Let a,b be the earlier hit counts; both are ≤t. After that flipped report the pure witnesses still have budgets t−a and t−b, and the reference has t−1. Give honest reference replies for t−a+t−b+1 further ordinary queries; at most one witness can be hit per query, so one witness survives. Follow it for t−1 more replies. The transcript of length (a+b or more initial replies)+one cross+the displayed tail is still ambiguous: more explicitly, at the time of the cross subtract any earlier uninformative queries from the needed tail length. This rules out 3t+1 attempts.

For exact sums with e≥1, erase the first e−1 attempts, and reserve one erasure for the cross interval if it has not yet been asked. If no cross is asked by the final attempted query, spend the reserved erasure on that last query instead. If the cross was already erased in the initial e−1, spend the extra erasure on any remaining query. All surviving intervals now hit at most one pure witness. The first 2t+1 honest surviving replies leave some pure witness live; follow it for the final t surviving replies. This gives an ambiguous history at 3t+1+e attempts. The same lower argument applies to bits via the stronger exact instrument.

### Anchor census

Using `fixture(4096)` from the [pinned open-path replay](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md), the ordinary forward scan gives 3191 singleton cuts including cut 0 and ends at 38903. They are disjoint from the two marks, and each anchor can be used once with each mark because the two intervals are different. No endpoint is supplied:
```js
const {lo,hi}=fixture(4096),Q=[3,5,7,11,13,61,151];
let X=[3],n=1;
for(let j=0;j<4096;j++){
 const Y=new Set();
 for(const p of X)for(const g of [lo[j],hi[j]]){
  const u=p+2*g;if(Q.every(q=>u===q||u%q!==0))Y.add(u);
 }
 X=[...Y];if(X.length===1)n++;
}
if(n!==3191||X.join()!=="38903")throw Error("anchor census");
```
This result distinguishes the information carried by an interval from the information carried by a one-bit answer to that interval. It is a finite certificate, not a renewal theorem.
