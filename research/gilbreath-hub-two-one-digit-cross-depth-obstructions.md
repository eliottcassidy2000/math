# Two one-digit obstructions in the reopened Gilbreath hub

The [nine- and ten-return languages reopen](https://github.com/eliottcassidy2000/math/blob/f3df15f60da00b5cebae35edbf1522d6aa202ff7/research/gilbreath-hub-joint-compatibility-reopens-after-six-and-seven.md), but [the ten-return language has no valid nine-window](https://github.com/eliottcassidy2000/math/blob/fc7080692a8f47bafe45e46b289d91ea48d3204e/research/gilbreath-hub-reopened-depths-no-window-heredity.md). Here is a localized certificate for the prefix side and a separate middle-window exclusion:

- **Nine-return prefix inside ten returns.** Prime 337 at depth ten has just phase 105. Prime 349 at depth nine has just phase 47. At **long return 2, block 2**, the former requires alternative 0 and the latter requires alternative 2. Thus one marked ternary digit and two prime tests suffice.
- **Centered eight-return window inside ten returns** (omit one return at each end). Prime 419 at depth ten has just phase 382. Prime 251 at depth eight has just phase 96. At **long return 7, block 5**, the former requires alternative 2 and the latter requires alternative 1. Again one digit suffices.

These certificates do not rely on enumerating any joint survivor. Each prime admits a whole box of words at its prescribed depth. With no shared-choice comparison, both boxes are nonempty, so the one-coordinate budget is optimal for each pair. Valuing the digits merely by “eligible somewhere” would discard the distinction.

## Replay

Use `blocks` from the [marked five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Check every prime residue for each prescribed depth, keep the surviving phases, then project those product boxes directly onto the one shared physical slot. Indices in the code are zero-based.
```js
function boxes(p,depth){
 const A=Array.from({length:p},(_,r)=>{
  const B=blocks.map(b=>b.flatMap((o,k)=>o.every(t=>(r+t)%p)?[k]:[]));
  if(B.some(b=>!b.length))return null;
  return B.filter((_,i)=>blocks[i].length>1);
 });
 return A.flatMap((_,r)=>{
  const B=Array.from({length:depth},(_,j)=>A[(r+60060*j)%p]);
  return B.every(Boolean)?[[r,B.flat()]]:[];
 });
}
for(const [p,d,j,r,k,q,e,h,s,l] of [
 [337,10,6,105,0,349,9,6,47,2],
 [419,10,34,382,2,251,8,29,96,1],
]){
 const f=(p,d,j)=>boxes(p,d).map(([r,B])=>[r,B[j]]);
 if(JSON.stringify(f(p,d,j))!==JSON.stringify([[r,[k]]]) ||
    JSON.stringify(f(q,e,h))!==JSON.stringify([[s,[l]]]))throw Error("bad certificate");
}
```
The depth-eight comparison is specific to the centered window; it does not assert that the two end windows are possible or impossible. This is a marked local-to-global wheel result, not a consecutive-prime claim. The transferable rule is the same one used in the [marked tournament deletion deck](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/04-computation/b3_gap_tournament_deletion_deck_codex_S14.py): preserve which physical slot a local report owns before trying to glue reports.
