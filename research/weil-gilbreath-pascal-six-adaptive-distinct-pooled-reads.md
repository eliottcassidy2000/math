# Six adaptive distinct pooled reads certify the four-toggle Pascal word

Scope: the [twelve-coordinate plateau](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), not a long-prime-block certificate. The actual toggle word is supported on A={2,3,4,12}; competitors are **all 299 words of weight at most three**, including zero. Other words need not be classified. One report may be wrong, silently. A read is any binary linear functional of the input; because the Pascal transform is invertible, use toggle coordinates. Distinctness is in the physical query mask. The [fixed pooled optimum is seven](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md); the adaptive optimum is **six, even without rereads**.

## Strategy

Read the four coordinates of A, with the expected answer 1 in each case. Reject on two or more discrepancies.

* No discrepancies: query the parity of A, expected 0. Accept on 0. On 1 query the parity of A plus one fixed outside coordinate, expected 0, and accept exactly on 0. A bad word on this branch must have precisely one missing actual toggle and no outside toggle: four observed ones cost it at most one lie. Its lie has already been used, so both parities report 1. The actual word can produce a 1 at most once.
* One discrepancy at i: partition A\{i} into a singleton B and a pair C. Read the two pools {i}∪B and {i}∪C, accepting only if both reports match their actual values. For the actual word the prior lie is spent. A competitor with one missing actual toggle must be missing i to be within one discrepancy of the recorded four bits: it differs at both pools, regardless of extra coordinates. A competitor with two missing actual toggles must be missing i and a second toggle; it has already spent its one lie and differs at the pool that excludes the other missing toggle. Three or four missing actual toggles cannot survive the first four reports. The two final pools here have sizes two and three and are distinct from the singletons.

## Lower bound and why the outside toggle matters

On the honest path of any five-query strategy, consider the first four forms restricted to A. If rank is less than four, a nonzero deletion has prefix distance zero. If the rank is four, some deletion has prefix distance one. Either deletion is a bad word and can mimic the first four reports, using at most one lie. The strategy at that point must accept either last response, since the actual word still has one lie left. Thus five queries fail, even allowing rereads and all twelve-coordinate pools.

In fact a six-query strategy restricted to A must physically reread. Its first five forms on the honest path must form a dimension-four length-five code of minimum distance at least two, or the same final-response argument applies. Such a code is the even-weight space: it is a hyperplane whose normal is nonzero at all five unit coordinates. If the first deviation is in response five, there are four bad deletion words located at the codewords e_i+e_5 for i<5 (using response differences from honest baseline). Each spent its lie and these four codewords form a basis. The sixth read must take value one on all four differences, hence must equal coordinate five on the code. The route above avoids the forced reread because the fifth-on-honest-path mask and its outside-augmented version agree on exactly the bad competitors still alive on that branch, but differ as physical masks. This extension would not work for an unrestricted unknown twelve-bit word.

## Replay

Below reorder the actual toggle coordinates to bits 0–3 and any chosen auxiliary coordinate to bit 4. Enumerate the actual word and every competitor at all seven lie positions (0 means no lie). The two branches also make the distinction between terminal syndromes, a marked auxiliary coordinate, and protocol geometry explicit.

```js
function outcome(x,lie){
 let used=[],i=0;function q(m){if(used.includes(m))throw Error("reread");used.push(m);let b=0;for(let z=m&x;z;z&=z-1)b^=1;return b^Number(++i===lie)}
 let bad=[];for(let j=0;j<4;j++)if(!q(1<<j))bad.push(j);
 if(bad.length>1)return false;
 if(bad.length===0)return q(15)===0||q(31)===0;
 let a=1<<bad[0], b=1<<((bad[0]+1)%4);
 return q(a|b)===0&&q(15^b)===1;
}
let runs=0;
for (let x=0; x<4096; x++) {
  let weight=0; for(let z=x;z;z&=z-1) weight++;
  if(x!==15&&weight>3) continue;
  for(let lie=0;lie<=6;lie++) {
    if(outcome(x,lie)!==(x===15)) throw Error([x,lie]);
    runs++;
  }
}
if(runs!==2100) throw Error(runs);
```

There are 2,100 checked pairs. Pooling changes the allowed instrument, not the arithmetic input family.
