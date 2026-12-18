# A 110-halving successor charges the whole cycle, not just its next gap

Using the [110-halving successor theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/defe06d647479262bf70ac53e514696dcf916af1/abstract-concepts/collatz-cheap-square-gap-successor-excludes-through-108.md), the [incoming-edge mod-9 test](https://github.com/eliottcassidy2000/math/blob/b7dc729e65070949a53ba27540ec134248050890/research/littlewood-collatz-square-marks-unconditional-dyadic-crossings.md), and the cycle product gives a stronger necessary bound. For a hypothetical positive odd Collatz cycle with k odd steps, h halvings, m square-sum marks, and r marked gaps of cost twelve ordinary moves,

    h − k ≥ 3m + 109r.

If its minimum is at least 2^14, then also

    117(k+h) > 517(3m+109r).

These constrain cycles that carry the named square marks. They say nothing about the existence of an unmarked cycle and do not require solving the live Pell norm at exponent 110.

## Nonoverlapping accounting

Every edge contributes a−1 to h−k, where a is its halving exponent. A marked edge has even a. If a≥4, charge at least 3 from the marked edge itself. If a=2, charge one from it and two from the immediately preceding edge: the prior exponent is odd and cannot be 1 by the mod-9 predecessor test. The predecessor is never itself a mark, since marks are separated by at least four odd steps. The charges are disjoint.

Every twelve-move gap has the exact word (2,1,2,3). Its successor mark has exponent at least 110 and is entered by the last exponent 3 of that word. Those two edges supply at least 109+2 instead of the baseline 3 already charged to the successor mark, a gain of 108. Inside the twelve-move gap, the intervening exponent 2 supplies a further 1. Neither that internal edge nor the final exponent 3 is already charged to any other mark. Distinct cheap gaps have distinct successors, and the gap interiors do not overlap. Thus each such gap adds 109.

## Global return

For the odd sites x_i of a cycle, telescoping the transitions gives 2^h=∏(3+1/x_i). At minimum M≥16384, (3M+1)^200 < 2^317 M^200 by exact integer arithmetic (it suffices to check M=16384). Therefore 200(h−k)<117k, and with X=3m+109r we have

    117(k+h)=234k+117(h−k) > 517(h−k) ≥ 517X.

This is the step that the local move-cost inequality cannot use. An expensive drop also has to be paid for by the rest of the cycle.

| Ordinary-move budget | r=0 | r=1 | r=2 | r≥3 |
|---:|---:|---:|---:|---:|
| 144 | m≤10 | impossible | impossible | impossible |
| 1,440 | m≤108 | m≤72 | m≤35 | impossible |

The previous separate-gap budget gave m≤3 and m≤102 with a cheap gap at the two respective budgets. The table here is a comparison of necessary shape inequalities, not a new minimum-period exclusion. It uses the named twelve-move word even if a successor with exactly 110 halvings does or does not exist.

## The archived 144 and 1,440 roles

- [The 144 divisor-sum fiber](https://github.com/eliottcassidy2000/math/blob/ae7c073e864d05be74fed85ba0a2bc164e026a6d/05-knowledge/results/session83_aliquot_divisor_grammar_20261028/CARRIER_AND_144_BRIDGE.md) keeps the source attached to a square total. Its literal Collatz bridge is the existing marked identity 7x+1=144v² for a two-halving, predecessor-eligible square-sum mark. The new charge uses the required predecessor rather than just the square total.
- [The 144-wrap Petersen observer](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) distinguishes observing a marked crossing from recovering the whole order. Here each extra charge is tied to a specific edge, and distinct supports are checked before summing.
- [The 1,440 factorial lock](https://github.com/eliottcassidy2000/math/blob/e02a49d15914a91738cc6caf572f9c5c19bb2654/05-knowledge/results/chanpak_changing_sources_readers_20261114/FACTORIAL_LOCK.md) is a different invariant on tournament contexts. It motivated checking which operation actually adds information: here the 144→1,440 modular lift does not exclude the first false Pell receipt, whereas the global return product increases the cost of any surviving cheap gap. The equality of numbers is not used to transfer a theorem.

```js
const M=1n<<14n;
if((3n*M+1n)**200n >= (1n<<317n)*M**200n)throw Error("height");
const caps=[144,1440].map(T=>[0,1,2,3].map(r=>{
 let best=-1;
 for(let m=2*r;m<=T;m++)if(517*(3*m+109*r)<117*T)best=m;
 return best;
}));
if(JSON.stringify(caps)!=="[[10,-1,-1,-1],[108,72,35,-1]]")throw Error("caps");
```
