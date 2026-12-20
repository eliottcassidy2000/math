# Eight prime tests certify the row-174 seed online, with zero lookahead

The globally optimal [eight-prime final-prefix panel](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md)
`{3,5,7,11,13,61,809,5897}`
also certifies **every intermediate prefix** of the 8,388,608-half-gap tape with at least 175 gaps: every cell at row 174 is 0 or 1, using only bands that have already arrived, past candidate positions, and the eight divisibility tests. In particular dropping 151 from the nine-prime online panel does not require a compensating interval report or lookahead. The final forced endpoint is 148,948,157. Earlier deadlines may be smaller; 174 is the sharp uniform deadline, because the [actual tape needs that depth](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4e/research/euclid-gilbreath-eight-million-actual-sharp-row174.md). The adjacent-witness lower bound for the final prefix also makes the uniform online panel optimal in cardinality and ceiling.

## Why the replay certifies the online rather than final-prefix statement

At append j, carry forward every reachable wheel position and its right-ending difference diagonal through depth 174. Each outgoing edge uses one of the two possibilities in that arriving raw half-gap band. The edge is accepted if the proposed position passes all eight divisibility tests. The recurrence for the child diagonal is a single left-to-right pass up the orders, with the prior diagonal providing the other parent. Shared older alternatives are represented by a reduced ordered decision diagram, so correlation between the two parents is retained. Duplicate states at the same position with identical diagonal may be merged. A singleton position permits a new independent variable indexing the distinct arriving diagonals. Crucially, no open state is removed because it won't extend to some later band. Every earlier row-174 cell remains unchanged on append, so checking just the new rightmost cell across all open states suffices. The depth test is an assertion, not a search for a later reset.

The first 2,097,152 appends were replayed from position 3, retaining all extant orders through 174. To split the remaining work, restart at the latest singleton position at or before the indicated left checkpoint. The existing [singleton-restart proof](https://github.com/eliottcassidy2000/math/blob/1d059a1a127a27fa45a484ba8513e5590fa12560/research/shannon-gilbreath-online-live-variable-compaction.md) supplies its last 175 source positions and their exact correlated alternatives. The initial rolling window of each restarted shard is computed conditioned only on reaching that already-arrived singleton, not on any future position. The previous shard covers every earlier append, so these overlapping restarts leave no gap. Exact magnitudes and the endpoint are used only by the fixture generator to supply the bands and as external validation, not supplied to the verifier. This tests the [open wheel vertices](https://github.com/eliottcassidy2000/math/blob/200390fcfbe97035d02596226f5fe78ead97cabd/research/weil-gilbreath-eight-prime-panel-online-doomed-vertex-reduction.md) as well as final-path vertices.

| Replay coverage | Row throughout once available | Positions at right checkpoint |
|---|---:|---|
| 1–2,097,152 (from initial position 3) | 174 | one |
| 2,097,152–3,145,728 | 174 | 52,568,077 or 52,568,081 |
| 3,145,725–4,194,304 | 174 | 71,378,617 or 71,378,621 |
| 4,194,302–6,291,456 | 174 | one |
| 6,291,456–7,340,032 | 174 | 129,286,987 |
| 7,340,032–8,388,608 | 174 | 148,948,157 |

## Reproduce

Use the source from the linked singleton-restart implementation, changing the final invocation to the following. Use the periodic wheel predicate from the [nine-test online note](https://github.com/eliottcassidy2000/math/blob/6bf02b556da71db17bee3b4231125a589dee1402/research/shannon-gilbreath-eight-million-online-sharp174-nine-tests-live-eight-variables.md) for speed. If running under Node, set `const notify = console.log;` before the implementation. One may leave the higher-reset diagnostic in the original implementation: asserting its provisional depth never exceeds 174 gives the same check.
```js
const Q=[3,5,7,11,13,61,809,5897];
for(const [from,to] of [[2097152,3145728],[3145728,4194304],
     [4194304,6291456],[6291456,7340032],[7340032,8388608]]){
  const R=onlineTail(Q,to,from,174);
  if(R.provisional!==174||R.final!==174)throw Error(JSON.stringify(R));
  if(to===8388608&&R.positions.join()!=="148948157")throw Error("end");
}
```
For the initial shard, delete the initialization from `let [end,endPos]` up to the declaration `function node`; replace it with `const endPos=3,start=0; let nodes=Array.from({length:256},()=>null),map=new Map(),arity=[];`. Delete the now-unused `source` function and the base-diagonal fill before `const parity`, and start with `states=[{p:endPos,d:-1,a:new Uint32Array(0)}]`. In the append loop set the child depth to `Math.min(j,cut)` instead of `s.d`. Replace the whole depth-extension loop and its failure test by `if(j>=cut&&a[d]>1)throw Error(JSON.stringify(['fail',j,p,d]));`. Run `onlineTail(Q,2097152,0,174)`; its sampled peak was 67 states and it made 558,404,522 diagonal requests before the last checkpoint. This configuration lets the diagonal grow by one order per append at the start and requires row 174 as soon as it exists.

The certificate is finite and does not imply a bounded binary row for longer prime tapes or prove Gilbreath's conjecture.
