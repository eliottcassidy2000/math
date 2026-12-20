# Feedback collapses the last high-noise tail to one extra attempt

The [simultaneous-cancellation fixed law](https://github.com/eliottcassidy2000/math/blob/a67ce1d49aadcd9823c34a0f6b9055a7076be2d9/research/gilbreath-row118-sharp-last-singleton-fault-tail.md) is not a lower bound on adaptive interval counts. At rows118–127 of the original 262,144-gap 47-wheel fixture, with no wrong reports but e announced erasures, the sharp number of **distinct adaptive attempts** is
```
e+1  when 0 ≤ e < M,
e+2  when M ≤ e < 262144,
impossible when e ≥ 262144.
```
Here M is 255149 for reference-match mod-3 bits and 255164 for full exact sums or exact-reference match bits. This certifies the marked true row against all wrong rows; acceptance on other correct-row tapes is not required. The original wheel, observations, and target all remain the same.

## Upper bound: first try a universal anchor, then pin a canceled anchor

The fixed-tail proof and [Shannon's independent saturation](https://github.com/eliottcassidy2000/math/blob/da9e9b7880161a2ee86275024936ca8e227484a8/research/shannon-gilbreath-row118-fixed-noise-full-ceiling-simultaneous-negative-tape.md) identify a marked cut S. Every bad tape moves S by −1 in units of four prime positions. Exactly M possible partners have displacement different from S's bad value on **every** bad tape (as mod-3 residues or as exact integers, respectively).

Ask intervals from S to universally safe partners. Any nonerased report either equals the actual reference and certifies, or differs and permits rejection. With e<M there is therefore a successful report by attempt e+1. If all M safe intervals erase, continue with unsafe S-incident intervals until one is received, with partner u. There are 262144−M distinct such intervals, enough because e<262144. If its report differs from reference, reject. Otherwise, on any remaining bad tape u has matched the nonzero displacement of S. Compare u with fresh neutral anchors until a report is received. A match to reference in both comparisons is impossible on such a bad tape, while the actual tape passes. These follow-ups do not touch S and cannot repeat any earlier physical interval. The entire branch needs at most e erased attempts plus two received reports.

There are more than enough forced neutral anchors. From the first 16,384 given bands and the wheel, 13,988 position layers are already singleton in a forward scan, including the initial cut. At the late branch at most e−M erasures remain, which is at most 6,994 in the modular case and 6,979 in the exact case. The prefix scan below certifies the neutral supply without taking an exact endpoint as input.

## Lower bound: put the first useless survivor on the all-erasure branch

The pure bad swap shifts only S, so an adversary erasing every S-incident interval wins when e≥262144. It also gives the general lower bound e+1.

For e≥M, suppose a policy promises at most e+1 attempts. Compare the marked true tape with both the pure bad swap and the **saturated** bad completion from the fixed-tail proof. A query distinguishing both must touch S and may use only one of the M nonsaturating partners. Therefore there are at most M physical intervals that distinguish both, regardless of whether answers are full sums or bits. Follow the all-erasure branch until the strategy asks its first interval that fails to distinguish at least one of those two bad tapes. Such an interval must occur within its first e+1 attempts; otherwise it would either repeat an interval or try to certify before any answer. Let this one report survive, and erase all remaining reports. Exactly one received answer then agrees with a known bad tape, and there are at most e erasures in the transcript. This proves e+2. The proof is about a fixed target and does not assume tests or tapes are probabilistically independent.

```js
const audit = ()=>{
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47],P=[],C=new Uint8Array(200000);for(let i=2;i<C.length&&P.length<16386;i++)if(!C[i]){P.push(i);if(i*i<C.length)for(let j=i*i;j<C.length;j+=i)C[j]=1;}
if(P.length!==16386)throw Error('sieve');
let A=[3],un=1,peak=1;
for(let i=0;i<16384;i++){const h=(P[i+2]-P[i+1])/2,l=h<3?h:3+4*Math.floor((h-3)/4)+((h-3)&1),g=h<3?[h]:[l,l+2];A=[...new Set(A.flatMap(x=>g.map(y=>x+2*y)).filter(u=>Q.every(q=>q===u||u%q)))];if(A.length===1)un++;peak=Math.max(peak,A.length);}
return [un,peak];};
if(String(audit())!=='13988,4')throw Error('neutral prefix');
```

In contrast to the fixed high-distance law, modulo three and exact sums differ here on only fifteen erasure budgets: e from 255149 through 255163 inclusive. Outside that interval the adaptive budgets coincide. The large numerical range is a finite physical capacity statement, not a claim about an ordinary noise level or infinite Gilbreath.
