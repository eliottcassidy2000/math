# All eight actual consecutive-prime masks share one phase modulo 2310

This upgrades the [shared mod-30 prime cube](https://github.com/eliottcassidy2000/abstract-structures/blob/b2912b96d0f13e03ba4ddebdd7aa4e51f255d913/abstract-concepts/gilbreath-actual-prime-three-switch-cube-shared-mod-30.md), which left four admissible phases mod 2310. Here all eight windows start at **221 mod 2310**. For each mask, bit j selects 18 rather than 12 for the first gap of pair j, the companion gap makes the sum 30, and the seventh gap is 12. The interval spans 102. Trial division certifies every one of its 103 integer positions in all eight cases.

| Switch mask | Start | Apex |
|---:|---:|---:|
| 0 | 94149416351 | 0 |
| 1 | 16529551721 | 6 |
| 2 | 59061645941 | 6 |
| 3 | 9968089121 | 0 |
| 4 | 5237377751 | 6 |
| 5 | 17695909991 | 0 |
| 6 | 18404142131 | 0 |
| 7 | 158602736051 | 6 |

Hence the even- and odd-mask banks have the same distribution of any two named gaps even after fixing the start phase modulo 2·3·5·7·11. This is again the three-switch parity trade: any two named positions depend on at most two of the three switch bits, and their remaining completions balance parity. The apexes distinguish the banks perfectly, at 0 versus 6. The offset pattern is the same as the [first unconditional cube](https://github.com/eliottcassidy2000/math/blob/2bd7c7f8d343a2f1d6addd5a1e388104e60bc966/research/cauchy-gilbreath-actual-prime-three-pair-marginal-bank.md); the new datum is the common five-prime wheel phase. It proves neither a minimum search ceiling nor a prime-2 wall failure.

## Independent replay
```js
const starts = [94149416351, 16529551721, 59061645941, 9968089121, 5237377751, 17695909991, 18404142131, 158602736051];
function prime(n) {
  if (n%2===0) return n===2;
  for (let p=3;p*p<=n;p+=2) if (n%p===0) return false;
  return n>1;
}
for(let w=0;w<starts.length;w++){
  const n=starts[w], want=[0];
  for(let j=0;j<3;j++) want.push(30*j+(w>>j&1?18:12),30*(j+1));
  want.push(102);
  const got=Array.from({length:103},(_,i)=>i).filter(i=>prime(n+i));
  if(n%2310!==221 || want.join()!==got.join()) throw Error(w);
  let row=got.slice(1).map((v,i)=>v-got[i]);
  while(row.length>1) row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
  if(row[0]!==6*((w^(w>>1)^(w>>2))&1)) throw Error("apex "+w);
}
```

The wheel screen only located candidates. The independent trial division above proves every claimed prime and every omitted composite exactly at these sizes, without a conjecture or probabilistic certificate.
