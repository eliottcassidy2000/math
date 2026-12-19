# The named span-294 tape has no all-prime start through 10^25

Extend [Littlewood's all-phase 10^24 sieve](https://github.com/eliottcassidy2000/math/blob/a5d91606bdbcc977f6c079f57b86d79c1937c99d/research/littlewood-gilbreath-span294-all-phase-exclusion-through-10e24.md) one decade. Neither orientation of the explicit longer tape can have all 47 marked sites prime at any positive start at most **10^25**. There is no guard or composite-hole assumption.

| Orientation | Allowed phases at 53# | Starts through the 199 sieve | After 499 | Last rejecting prime |
|---|---:|---:|---:|---:|
| Forward | 544,320 | 24,040 | 14 | 809 |
| Reflected | 544,320 | 24,033 | 10 | 751 |

The final candidates are 5833015169614534888894139 (forward; offset 248, divisor 809) and 8980823545853398741864837 (reflected; offset 154, divisor 751). All 24 final witnesses below have proper, not equal, divisors.

## Replay

Run the linked bitset code with `limit=10n**25n` and `length:198` in its prime list, stopping before `const d=C.map(run)`. Retain the trial-division check of starts through 499; the terminal sieve is allowed to assume larger starts, whether or not all retained candidates in fact exceed 499. Append inside replay:
```js
const d=C.map(run);
const w=[[["7775665649589511217741429",260,503],["333471951726098133645929",92,503],["424475615787776962416239",102,509],["4925814366520611004107899",18,521],["1111549038000528516846689",290,547],["3287603262345840025194839",152,557],["9331672922423033915900399",248,557],["8500411791754503724080209",248,569],["7658410370829830234349959",92,571],["6567113193282663735160679",204,587],["8067149453884266925736789",114,593],["1557025463178095963850029",102,659],["8530707151572857359225349",182,797],["5833015169614534888894139",248,809]],[["4851053047983898553950627",250,521],["3097292255962573060284367",70,541],["5604522006696405594794467",60,541],["3947016146353666581808087",82,547],["9987022118887044770861797",40,557],["6748119940621972049039377",234,563],["6202577851400135255823247",96,571],["440813422745562378604567",286,607],["422455332852511829763367",192,613],["8980823545853398741864837",154,751]]];
for(let i=0;i<2;i++){
 if(d[i].phases!==544320 || d[i].survived.length!==[24040,24033][i])throw Error("199 count");
 let alive=d[i].survived.map(BigInt);
 for(let p=211;p<=499;p++)if(prime(p))alive=alive.filter(n=>!C[i].some(z=>
   n+BigInt(z)>BigInt(p) && (n+BigInt(z))%BigInt(p)===0n));
 if(alive.map(String).sort().join()!==w[i].map(a=>a[0]).sort().join())throw Error("499 count");
 for(const [s,z,p] of w[i])if(!C[i].includes(z)||!prime(p)||
   (BigInt(s)+BigInt(z))%BigInt(p)!==0n||BigInt(s)+BigInt(z)<=BigInt(p))throw Error("bad divisor");
}
return d;
```

The largest phase index fits well within safe integer arithmetic (306,851 bit positions); phases and starts themselves are kept in BigInt. The search covers this named rival, not every longer tape. The separate [guarded 10^26 result](./hadamard-gilbreath-span294-guard-cap61-through-10e26.md) extends farther only by imposing a guard cap.
