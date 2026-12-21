# Nineteen adaptive attempts suffice for four lies in the 193-probe bank

Keeping Euler's same five opening probes, the 64 labeled K4 cores can be distinguished with up to four silently flipped answers in **19 attempts**, with no physical reread. The [prior bracket 18–20](euclid-chan-pak-k4-four-lie-adaptive-budget.md) narrows to **18–19**. A depth-17 binary decision tree cannot have 64×3214 leaves, since that is greater than 2^17. No exclusion at 18 is asserted.

Take Euclid's replay, including Euler's probe generator and the two-candidate separation test. Keep the branch feasibility checks unchanged. On just two of the 32 opening transcripts, change the trial order to break the weight heuristic's near ties; the exact verifier still explores both children of each accepted query. The other 30 transcripts work without any change of order.

In solve, before go is defined, add:
```js
let jitter=false, seed=18905;
const R=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/4294967296};
```

In each entry pushed onto L, replace the imbalance key with:
```js
d:Math.abs(p-v)+(jitter ? R()*Math.max(2,2**(r-6)) : 0)
```

In the opening-transcript loop, just before the call to go, set:
```js
jitter = t===11 || t===14;
```
Do not reset the seed between these transcripts. Finally check:
```js
const r=solve(data,4,0,19);
if(r.failures.length||r.nodes!==184308)throw Error(JSON.stringify(r));
```

All 32 roots pass, 184,308 search nodes total. The seed only orders candidate physical masks; it does not change the semantics of a report or use randomized decoding. The resulting guaranteed decision policy has worst-case depth at most 19. The old reserve u+v+1 distinct separating probes for a two-core branch still applies; the verifier always removes the used physical masks. This is a noisy query result and does not decide a Chan–Pak path-count target.
