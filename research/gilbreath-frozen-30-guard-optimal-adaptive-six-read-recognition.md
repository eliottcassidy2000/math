# Six adaptive reads recognize the frozen 30-cycle with one wrong answer

Among the 62 connected cycles on the pinned span-683 sites and palette, identifying whether the unknown is the original one takes eight fixed edge-membership questions but only **six adaptive questions** with one wrong answer. There are no rereads. Use the [frozen-board census](https://github.com/eliottcassidy2000/math/blob/5546c51f7727fd78ba6b57a88f88cf0b1a48a31b/research/gilbreath-frozen-guard-full-fibers-and-30-edge-mark-budget.md) for the complete candidate family and the fixed budgets.

## General lower bound

Follow the target's truthful answer path until its first prefix that certifies the target despite one allowed error. Every rival must differ in at least two of those queried bits. Thus its length t is at least the size of an optimal fixed bank tolerant of one erasure. Some rival survived the length-(t−1) prefix and just acquired its second disagreement. Reverse only the t-th answer: the target and that rival can both produce this branch with one wrong answer. At least one further question is forced there. Hence adaptive one-error recognition costs at least the fixed one-erasure budget plus one. Here the one-erasure budget is five, with four explicit rival supports in the census.

## Matching strategy

Read the left column in order. At the first answer different from the original's membership bit, switch to the corresponding continuation. Reject on any further disagreement, accept otherwise. Accept also if the spine agrees throughout.

| Spine edge | Continuation |
|---|---|
| (42,551) | (132,551), (42,485), (132,485), (126,593), (42,641) |
| (132,551) | (162,653), (132,575), (198,641), (132,623) |
| (126,593) | (42,641), (126,575), (162,653) |
| (198,641) | (132,485), (198,617) |
| (162,653) | (102,665) |

Append this check to the census (a.marks lists connected rival difference supports using its row-major eligible-edge order). It tests every physical fault slot and the no-fault case on all 62 boards, 434 scenarios.

```js
const spine=[8,13,23,85,31], after=[[13,9,14,23,12],[31,19,85,18],[12,25,31],[14,86],[61]];
for(let j=0;j<spine.length;j++){
 const tape=spine.slice(0,j+1).concat(after[j]);
 if(tape.length!==6||new Set(tape).size!==6)throw Error("reread or budget");
}
function decide(word,fault){
 let q=0;
 const read=e=>Number(word.includes(e))^Number(q++===fault);
 for(let j=0;j<spine.length;j++)if(read(spine[j])){
  for(const e of after[j])if(read(e))return false;
  return true;
 }
 return true;
}
for(const w of [[],...a.marks])for(let b=-1;b<6;b++)
 if(decide(w,b)!==(w.length===0))throw Error("ambiguous leaf");
```

Compare the [adaptive additive bank](https://github.com/eliottcassidy2000/math/blob/c5c0810d64953678d59c2e56868c45eaa4efa5f6/research/erh-additive-power-bank-global-adaptive-one-error-cut-budget.md): both retain a marked fault history, but this proof recognizes just one target in a finite binary family, not all ledgers. The guard boards are modular, not consecutive-prime realizations.
