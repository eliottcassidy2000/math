# The four cap-five carrier obstructions persist for every larger prime menu

[Lagrange's exact frontier](https://github.com/eliottcassidy2000/math/blob/5b814d51170f8d3b70bb0f61d079afbacf70b556/research/lagrange-gilbreath-capfive-joint-wheel-29-through59-frontier.md) found four forbidden pairs for the cap-five, half-span-625 carrier on the 1155 wheel, among added primes 29 through 59. **The same four pairs are the complete obstruction list for any finite set of added primes at least 29:**
```
(29,37), (29,41), (29,43), (31,47).
```
In particular there are no genuinely higher-order feasibility obstructions in this whole infinite menu. This statement allows the root phases to be chosen jointly; it does not prescribe them. It is only about carriers, not about optimizing a marked packing or keeping an old fourth-row word.

### Certificate by four universal witnesses

Necessity is a finite phase scan on each pair, checked again below. The sorted allowed positions connect iff the frame endpoints survive and all consecutive spacings are at most five. Deleting further points cannot repair a gap.

For sufficiency, every set avoiding those four pairs restricts in [29,59] to a subset of one of the four maximal menus. For each menu, the replay specifies a **single** cap-five word whose selected offsets omit a class not only at primes in that menu but at **every prime at least 61**:

| Maximal core from 29 through 59 | Sites in its witness |
|---|---:|
| 29,31,53,59 | 166 |
| 29,47,53,59 | 166 |
| 31,37,41,43,53,59 | 163 |
| 37,41,43,47,53,59 | 162 |

The witness root is 527 mod 1155. Directly test primes up to the number of sites. Larger primes cannot be covered by those sites. For any finite menu choose a missing residue at each prime and glue the root phases by CRT, retaining the same word. The search used a beam of candidate allowed-position sets, but completeness depends only on the four displayed witnesses and the exact forbidden-pair checks, not on exhaustiveness of that search.

This extends the [finite-prime-core mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) using a certified tail that does not change the chosen path. The [rootless-wheel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) explains why class omission is a sieve test and not adjacency. Our [coupled phase computation](https://github.com/eliottcassidy2000/math/blob/d2443afa1c86ce45f102fb0b7bd413aa37220c91/research/weil-gilbreath-forced-physical-offsets-and-coupled-prime-phases.md) shows why this does not generalize to asking for a specified observation. Small primes 13,17,19,23 are excluded from the menu; they can block the raw cap-five carrier already. No actual prime occurrence follows.

```js
const P=[29,31,37,41,43,47,53,59], bad=[[29,37],[29,41],[29,43],[31,47]];
const rows=[
  [
    [
      29,
      31,
      53,
      59
    ],
    "345454534545153343534545435435334515451515424533454545345334353345151542435334335453454243354545153334534335345345454353451515451533454545343534335345151545151545454"
  ],
  [
    [
      29,
      47,
      53,
      59
    ],
    "345454515451515334353433534354545451542451542453345454534533345345451545153334335453453343533451515424533433534354545451545151533453345153453454543543515154543545454"
  ],
  [
    [
      31,
      37,
      41,
      43,
      53,
      59
    ],
    "345454534545153343534545435435334515433515334353454545345333435435151545453343354534542433545451515453343353453454545334515154515154545453454543534515154543545454"
  ],
  [
    [
      37,
      41,
      43,
      47,
      53,
      59
    ],
    "34545453454515334353451534354545451543351533453345454354533343545451545453343354534542433545451545453433534354545453345151533453345153453454543543515154543545454"
  ]
];
const A=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const cap=V=>V[0]===0&&V.at(-1)===625&&V.every((x,i)=>!i||x-V[i-1]<=5);
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
for(const [p,q] of bad)
 for(let r=0;r<p;r++)for(let u=0;u<q;u++)
  if(cap(A.filter(s=>(r+2*s)%p&&(u+2*s)%q)))throw Error("forbidden pair");
for(let m=0;m<256;m++){
 const S=P.filter((_,i)=>m>>i&1), free=!bad.some(x=>x.every(p=>S.includes(p)));
 if(free!==rows.some(([M])=>S.every(p=>M.includes(p))))throw Error("maximal menus");
}
for(const [M,w] of rows){
 let s=0,V=[0];for(const g of w)V.push(s+=+g);
 if(!cap(V)||V.some(s=>!A.includes(s)))throw Error("carrier word");
 const tests=[...M,...Array.from({length:V.length-60},(_,i)=>61+i).filter(prime)];
 for(const p of tests)if(new Set(V.map(s=>(2*s)%p)).size===p)throw Error("prime "+p);
}
if(rows.map(x=>x[1].length+1).join()!=="166,166,163,162")throw Error("site count");
```
