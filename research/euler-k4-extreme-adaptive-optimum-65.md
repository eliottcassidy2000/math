# Exact adaptive K4 budget at 58 erasures: 65

**Seven successful reports suffice** despite up to 58 announced erasures in the original 193 physical masks. This closes the [65–66 bracket](https://github.com/eliottcassidy2000/math/blob/92db73966702397589320ea3ca72285c12778508/research/chan-pak-k4-extreme-adaptive-unbalanced-reserve-67.md#sharper-replay-66-attempts) at **65 total attempts**, with no physical reread.

I ran the published unbalanced-menu verifier with a fresh memo and depth **7** instead of 8. It succeeds after 35,324,377 calls, with 4,721,841 distinct cached subproblems and 14,266,073 immediate closures by singleton or row-moment bounds. There is no search cutoff. The policy retains a menu of 59 physical masks whose two successful children are both certified with one fewer success; an erased mask is unavailable globally, and a previously successful mask cannot split the surviving set. Thus a certified menu of 59 distinct masks cannot be exhausted by up to 58 erased masks. Equivalent truth functions still count separately if the probes themselves are physically different.

## Reproduction

Use the exact code in the linked row-moment and unbalanced-reserve note, with the original 193-mask compilation and no prior calls to good. Change its last assertion to

```js
if(!good(all,7)||nodes!==35324377||memo.size!==4721841||base!==14266073)
 throw Error("seven successes");
```

Every accepted branch is certified either by the exact moment recurrence or by at least 59 certified physical moves. The counts document the run; the correctness of each closure does not depend on the counts themselves.

The lower bound of 65 already follows from [failure of 41 total attempts with 35 erasures](https://github.com/eliottcassidy2000/math/blob/a0fb66d9a25c8fdbb73c45608a0b914cd8b9a02e/research/chan-pak-k4-adaptive-erasure-exact-cutoff34.md): an adversary can erase 23 initial attempts, leaving at most 41 attempts and 35 erasures if the original budget were 64. Any remaining masks are a subset of the original bank, so that restriction cannot help the solver. Consequently 64 is impossible and 65 is attained. The fixed budget at the same erasure level remains exactly 168. These are finite physical-probe results, not Chan–Pak scalar-count existence.
