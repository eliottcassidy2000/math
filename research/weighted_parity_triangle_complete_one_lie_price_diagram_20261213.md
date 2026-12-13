# The complete one-lie price diagram for the mixed parity triangle

The three primitive reads are the two independent bits x,y and their XOR z=x⊕y, with positive prices a,b,c and a≥b. Recover z with one adversarially false reply and repetition allowed. This completes the **one-lie** price diagram left over from the [branching strategy](https://github.com/eliottcassidy2000/math/commit/ee4287c5f42213ea6233fc2104d2eb062dd72d93) and [Riemann’s all-budget cut bound](https://github.com/eliottcassidy2000/math/commit/850ad2c50bb1824c56f311b9a71069b94d218c46).

| Price regime | Exact worst-case adaptive cost |
|---|---:|
| c≤a | 3c |
| a≤c≤a+b | min(3c, 2a+max(3b,c)) |
| c≥a+b | 2(a+b)+max(b,a−b) |

The overlap at the boundary gives identical answers. The middle region includes c<3b, which the all-budget cut bound does not settle. For example at (51,20,55) the exact cost is **162**, against 165 for gaps alone and 173 for colors alone; the two-tape cut gives 157. This is an abstract price model, not a claim of prime realizability.

## Proof

For c≤a, tapes differing only in x must be separated three times in the adversarial alternating transcript, and the cheapest distinguishing read is z. Repeat z three times. For c≥a+b, simulate each direct z read by two color reads and their XOR. Every false simulated reply consumes at least one actual lie; the simulation cannot increase cost. Thus the independent two-bit optimum applies, namely 2(a+b)+max(b,a−b) by the [weighted forest rule](https://github.com/eliottcassidy2000/math/blob/cf4e0ee172822c66df1375e61a7ba85a28f062d9/research/gilbreath-weighted-adaptive-parity-repeated-reads.md).

Now take a≤c≤a+b (so c≥a≥b). Symmetry under adding a true tape makes any first answer equivalent to zero. If the first two reads are the same, the exact costs of those choices are:

- zz: 3c. Agreement settles the target; disagreement spends the lie and one truthful z is cheapest.
- xx: 2a+max(3b,c). Agreement fixes x without spending any lie on its worst branch and leaves a one-lie read of y at price b per repetition. Disagreement spends the lie and one truthful z is cheapest.
- yy: 2b+max(3a,c), never cheaper than xx in this price range.

The choice of the second read can depend on the first answer, but the first-answer symmetry gives the same optimum for each branch. If the first two reads are distinct, normalize both answers to zero by translating the true tape. Exactly three possible tapes survive: the two queried bits are 00 with one lie still available, 10 with none, or 01 with none.

Let the two queried types be q,r. If the third read repeats q, answer 0 leaves the base and the r-flipped neighbor with remaining allowances 1 and 0. If their targets differ, two more reads of the cheapest query separating them are necessary and sufficient; otherwise no more are necessary. Answer 1 leaves the base and the q-flipped neighbor, both now truthful, and at most one cheapest separating query is needed. Repeating r is symmetric. If the third read is the unused type, answer 0 leaves only the base; answer 1 leaves all three tapes but no remaining lies. The smallest noiseless worst-case cost on those three is c: either read z once, or non-target reads require both colors on one branch and cost a+b≥c. (If z is one of q,r the same three-tape argument still requires both colors on a branch.)

Adding the first two prices, the three distinct cases have exact costs:
```
xy : a+b+min(a+max(2b,a), b+2a, 2c)
xz : a+c+min(a+2b, b+c)
yz : b+c+min(b+2a, a+c)
```
Each candidate inside these sums is at least min(3c,2a+max(3b,c)) after adding its prefix cost. For xy, the repeat-x total is 2a+3b if a≤2b and 3a+b otherwise, both at least the smaller candidate; repeat-y costs 3a+2b and the unused-type branch costs a+b+2c≥3c. For xz and yz the totals are 2a+2b+c or a+b+2c, again above the smaller candidate. Thus observing two different types before any repeat cannot improve the two-repeat policy with one lie. This does not assert the corresponding exact formula at higher budgets in the remaining regimes.

## Finite check

The exact discrepancy-state recurrence independently checks 3,840 positive integer triples of prices. It stops when only one target value is consistent. There is no need to requery a bit whose value is already known: its truthful answer is predictable, and skipping such a query cannot worsen the adversarial guarantee.

```javascript
function exact(w,e=1){
  const tapes=[[0,0,0],[0,1,1],[1,0,1],[1,1,0]], memo=new Map;
  function val(t){
    const key=t.join(",");
    if(memo.has(key))return memo.get(key);
    let mask=0;
    for(const v of tapes)if(v.reduce((d,s,i)=>d+t[2*i+1-s],0)<=e)mask|=1<<v[2];
    if(mask!==3)return 0;
    let best=Infinity;
    for(let i=0;i<3;i++)if(Math.max(t[2*i],t[2*i+1])<=e){
      const a=t.slice(),b=t.slice();a[2*i]++;b[2*i+1]++;
      best=Math.min(best,w[i]+Math.max(val(a),val(b)));
    }
    memo.set(key,best);return best;
  }
  return val([0,0,0,0,0,0]);
}
let checked=0;
for(let a=1;a<=15;a++)for(let b=1;b<=a;b++)for(let c=1;c<=32;c++){
  const f=c<=a ? 3*c : c>=a+b ? 2*(a+b)+Math.max(b,a-b) : Math.min(3*c,2*a+Math.max(3*b,c));
  if(exact([a,b,c])!==f)throw Error(JSON.stringify([a,b,c,f]));
  checked++;
}
if(checked!==3840)throw Error(checked);
```
