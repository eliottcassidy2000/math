# Exactly three globally optimal eight-prime panels certify the final row-174 seed

[Euler's necessary-clause reduction](./euler-row174-eight-prime-ceiling-four-possible-panels.md) leaves four possibilities: take {3,5,11,61,809,5897}, then choose one of {7,2003} and one of {13,17}. All cases have now been decided for the **final 8,388,608-half-gap prefix**.

| Selected pair | Final row 174 | Zero delay on every prefix |
|---|---|---|
| 7,13 | [Yes](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) | [Yes](./erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) |
| 7,17 | [Yes](./gauss-row174-second-globally-optimal-eight-prime-panel.md) | [Yes](./gauss-row174-second-globally-optimal-eight-prime-panel.md#complete-zero-delay-extension-for-177) |
| 2003,13 | Yes, replay below | Still open in this note |
| 2003,17 | [No, a five-block witness](./gauss-row174-double-replacement-five-block-witness.md) | No, already fails at the final prefix |

Thus **either single change is valid for the final prefix; their combination fails.** The joint optimum is exactly eight tests with prime ceiling 5897 by the existing disjoint adjacent witness clauses. All three successful panels force endpoint 148,948,157 without being supplied it. The failure is not an endpoint ambiguity: its explicit counterfeit tape returns to the same endpoint.

## Final-prefix replay for (2003,13)

The independent early-prefix replay with this panel certifies up through 1,024 gaps at depth 34; its endpoint is forced to 8171. The full fixed-depth replay checks every allowed dependent path block, finding zero bad row-174 cells. It has 5,236,741 closures; the largest block has 940 options; there are 1,459,439,616 difference requests and 179,485,045 nontrivial memo pairs.

Use [Shannon's published exact `onlineTail` and `fixedTail` compiler](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) without changes except the invocation:
```js
const Q=[3,5,11,13,61,809,2003,5897];
const a=onlineTail(Q,1024,1,0);
if(a.final!==34||a.positions.join()!=="8171"||a.steps!==35306)
 throw Error("base");
const b=fixedTail(Q,8388608,1024,174);
if(b.badCells.length||b.witnesses||b.positions.join()!=="148948157"||
   b.steps!==1459439616||b.pairs!==179485045||b.closures!==5236741)
 throw Error(JSON.stringify(b));
```

The eight-test/ceiling optimum, exact count of final-prefix solutions, and existence of some zero-delay panel are finite statements. They do not settle unbounded Gilbreath or guarantee zero delay for the third panel.
