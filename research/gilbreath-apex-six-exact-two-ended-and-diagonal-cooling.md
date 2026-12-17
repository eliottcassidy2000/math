# Two-ended cancellation at apex six

Extend the [unrestricted 34-half-gap census](https://github.com/eliottcassidy2000/math/blob/79dc55ca6143af100afa2506f95651fa6d2dc34b/research/gilbreath-single-gap18-unrestricted-apex-six-34.md). Its 270,680 classes up to reversal have half-gap apex six, exactly one half-gap nine, and all others at most eight. The [one-ended cutoff](https://github.com/eliottcassidy2000/math/blob/fd76b9185a20d50e7763c00d256549a4f6bddd3b/research/gilbreath-unrestricted-apex-six-wall-cooling-127.md) is 127 when the output must be one.

Prepend odd x and append odd y to the ordinary gaps 2w. The final answer is |L(x)-R(y)|: the two penultimate cones depend separately on x and y. L and R fold their respective input by each successive left or right edge of the original triangle, top to bottom. Cancellation for all independent odd x,y≤H means both maps are constant at the same value. This is stronger than matching when x=y.

* Independent cutoff: **69**, attained by exactly two reversal classes. The common plateau is **11**, and at 71 the readouts are 9 and 11. Witnesses: `1891234323456787876636563616545672` and `1891234323456787876654563618345672`.
* If both must cool to **one**, the maximum is **5**. Common output levels at x=y=1 are 1, 3, 9, 11, with respective independent cutoffs 5, 5, 29, 69.
* With a common odd input, exactly **nine** classes match at *every* positive odd height. For example, `1546576654545678912453661872127657` gives matching outputs 11 at 69, 9 at 71, and 249 at 401. Neither readout is constant. Excluding the nine, the best common-input cutoff is 117 (22 classes).

The wheel condition is only admissibility, not a located consecutive-prime word. Two variable odd boundaries are not the prime-2 Gilbreath wall.

## Exact interval transport

A fold t↦|t−c| for even c sends a contiguous odd interval to a contiguous odd interval. The maximum is the larger endpoint distance, and the minimum is 1 if c is in the interior, otherwise the smaller endpoint distance. Thus the whole range can be read with only its two endpoints; a first collapse of a nonconstant odd interval is necessarily to {1}, not to eleven. Later folds can move that singleton. For the common-input check, at any h above both sums of the controls the maps are the original input minus the respective sum. Testing at one odd height beyond both sums covers the remaining infinite ray.

## Complete replay

Append to the linked census after defining D and grow. Reversal just swaps the two readouts.

```js
const [,H]=grow(6), count={}, best={};
let n=0, same=0, maxRect=0, rect=[], forever=[], maxFail=0, late=0;
const sum=C=>C.reduce((s,v)=>s+v,0);
const f=(C,h)=>C.reduce((v,c)=>Math.abs(v-c),h);
for (const w of H) if (w.includes("9")) {
  n++;
  let a=Array.from(w,Number), L=[], R=[];
  while(a.length){ L.push(2*a[0]); R.push(2*a.at(-1)); a=D(a); }
  const b=f(L,1);
  if(b!==f(R,1))continue;
  same++; count[b]=(count[b]??0)+1;
  let x=1;
  while(f(L,x)===b && f(R,x)===b)x+=2;
  best[b]=Math.max(best[b]??0,x-2);
  if(x>maxRect){maxRect=x;rect=[];}
  if(x===maxRect)rect.push(w);
  const S=Math.max(sum(L),sum(R));
  let y=1;
  while(y<=S+1 && f(L,y)===f(R,y))y+=2;
  if(y>S+1)forever.push(w);
  else {
    if(y>maxFail){maxFail=y;late=0;}
    if(y===maxFail)late++;
  }
}
if(n!==270680||same!==165577||JSON.stringify(count)!=='{"1":2247,"3":104,"9":34,"11":163192}'||
   JSON.stringify(best)!=='{"1":5,"3":5,"9":29,"11":69}'||
   maxRect!==71||rect.length!==2||forever.length!==9||maxFail!==119||late!==22)throw Error("census");
```


## Actual-prime exclusion through 10^17

None of either independent-optimum word's two orientations can occur starting at an actual prime up to 10^17. Thus actual 34-gap blocks under these apex-six hypotheses cannot guarantee independent two-ended cancellation through odd height 69 there; the upper bound in this range is **67**. This does not assert sharpness at 67.

Use the [one-ended champion sieve](https://github.com/eliottcassidy2000/math/blob/0aa1a8129b649cfb4f456f956bf2c91ff44bef2b/research/gilbreath-apex-six-cooling-127-actual-start-sieve.md) independently on all four oriented words. Each span is 330. Trial-divide all required sites for each prime start at most 997; none passes. For larger starts retain classes in the 41# wheel, then keep starts through 10^17 that also pass 43. The table gives their count and the largest least divisor needed in the remaining sieve.

| Half-gap word | 41# classes | Starts through 43 | Largest least divisor |
| --- | ---: | ---: | ---: |
| `1891234323456787876636563616545672` | 15708 | 2041272 | 313 |
| `2765456163656366787876543234321981` | 15708 | 2041031 | 463 |
| `1891234323456787876654563618345672` | 22176 | 3220716 | 283 |
| `2765438163654566787876543234321981` | 22176 | 3220616 | 269 |

Replay by substituting each row's half-gap word for `w` in the linked sieve, building the bank through 41 as there, and replacing the final assertions with the row's counts and largest divisor. For a common small-start cutoff one may extend the trial division to all prime starts at most 997 and the outer sieve to all primes at most 997; every 41# address in each run already exceeds 997. Take masks on all 35 offsets, not just the large gap, and use integer division to bound the number of periods before 10^17. Each test is a necessary-prime exclusion; no composite guards on the unlisted positions are required.
