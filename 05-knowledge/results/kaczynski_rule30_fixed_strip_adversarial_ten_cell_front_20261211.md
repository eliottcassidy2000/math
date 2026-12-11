# A ten-cell front improves the uniform Rule 30 strip bound

2026-12-11. [Euclid's fixed-boundary classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796981708373209) freezes two cells in nine ticks with three cells of lookahead. With more lookahead, ten cells freeze in **44 ticks**, even if the right input to the observed prefix is adversarial at every tick. Hence the fixed-left-1 strip of width h reaches its known attractor within 22h/5+3 ticks. This modestly improves the previous 9h/2 bound; it is not a sharp transient law.

Use the first 18 sites of the strip. A state records the leftmost site in bit zero, and the tenth site through bit nine. The target is the permanent alternating prefix 01 repeated five times. For a non-target state, let rank be one plus the larger of the ranks after the two possible right bits, assigning rank zero on the target. This is an exact adversarial control computation with no assumption on the right time trace. The finite rank search has no cycle outside the target and has maximum 44; all 2^18 initial states are covered.

```js
const h=18,N=1<<h,mask=N-1,hi=1<<(h-1),prefix=(1<<10)-1;
const ranks=new Int8Array(N);ranks.fill(-1);
function rank(x){
 if((x&prefix)===682)return 0; // 0,1,0,1,... starting at bit zero
 if(ranks[x]>=0)return ranks[x];
 if(ranks[x]===-2)throw Error("cycle outside the permanent prefix");
 ranks[x]=-2;
 const y=(((x<<1)|1)^(x|(x>>>1)))&mask;
 const z=y^((~x)&hi); // changing the input matters only when the current last bit is zero
 return ranks[x]=1+Math.max(rank(y),rank(z));
}
let max=0;
for(let x=0;x<N;x++)max=Math.max(max,rank(x));
if(max!==44)throw Error(max);
```

Once the prefix is alternating it is permanent, regardless of the rest of the strip. Its last cell is 1, so the remaining suffix again has fixed-left 1. Iterate in blocks of ten until the suffix is shorter than 18; use the original nine-per-two bound for that remainder. Since the remainder is at most 17, its excess over 22/5 per cell is bounded by 3 including rounding. The accounting applies to either fixed right boundary.

The extra lookahead is material: for freezing ten sites, padding by 3–7 cells gives exact adversarial maximum 45, whereas padding by 8–12 gives 44. These uniform certificates concern an adversarial right trace on the local prefix; they do not assume all those traces are realized by a finite fixed-boundary strip.
