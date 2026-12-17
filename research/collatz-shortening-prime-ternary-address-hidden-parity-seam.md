# The shortening prime has a hidden parity seam on 409 marked repairs

The [two-trit cutoff](https://github.com/eliottcassidy2000/math/blob/4f05eda7375089d2b14b0aafa5155887866e37a1/research/collatz-shortening-prime-minimal-ternary-veto-digits-through83.md) prices the rejection at each repair's actual address. Test **all nine alternate ternary addresses** of the same marked origin instead. For each, retain all exponent phases compatible with it; compare a joint square-by-square reading to two separate square queries after forgetting the remaining nonternary phase.

On 5/13 the unshortened clock has nine phases, so a full two-trit address fixes its phase. There is no difference between the two queries and their joint test. On 12/13 the observable clock has 18 phases after quotienting the sign half-turn. Each address mod 9 then has two phases, one of each parity. The only possible hidden defect is that the left endpoint is square on one parity and the right on the other. This happens on **627 alternate addresses across 409 of the 584 rows**. On **59 rows** it happens at the actual marked address (address zero relative to the stored origin). Thus even keeping the full active ternary address does not allow one to replace the joint test by two separate square readings.

Over all nine alternate addresses, the joint test rejects 18,984 addresses on the 2,822 5/13 rows and 2,973 on the 584 12/13 rows. These counts include addresses that are not the original mark; they do not change the through-83 or through-84 exclusions.

Replay: generate the unshortened prime-19,131,877 RAW masks as in the [visibility note](https://github.com/eliottcassidy2000/math/blob/b054d8d579b03bc7a0d817eed4ff40470157c1d7/research/collatz-first-ternary-shortening-visible-in-square-masks.md) at cap 83. Append:

```js
const Q={};
for(const r of R){
 const z=r.phases[0],S=Array.from({length:9},(_,i)=>i), proj=x=>new Set(x.map(t=>t%9));
 const L=proj(z.L),M=proj(z.R),B=proj(z.B);
 const H=S.filter(i=>L.has(i)&&M.has(i)&&!B.has(i));
 let a=Q[r.kind]??=[0,0,0,0,0];a[0]++;a[1]+=9-B.size;a[2]+=H.length;
 a[3]+=Number(!!H.length);a[4]+=Number(H.includes(0));
 if(r.kind===12)for(const i of H){
  const parity=S=>[...new Set(S.filter(j=>j%9===i).map(j=>j%2))];
  const l=parity(z.L),m=parity(z.R);
  if(l.length!==1||m.length!==1||l[0]===m[0])throw Error("seam");
 }
}
if(JSON.stringify(Q)!=='{"5":[2822,18984,0,0,0],"12":[584,2973,627,409,59]}')throw Error("counts");
```
