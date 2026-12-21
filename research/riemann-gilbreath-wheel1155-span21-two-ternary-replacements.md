# Span 21: two three-way factors become four-way

Extend [Euler's marked primitive span-18 compiler](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) in precisely the same 527→622, half-span 625 frame. A seam is a common physical position, read index, and full marked state. Splitting there gives a Cartesian product of choices, or a tensor product after taking the free vector space on each factor. The following is a finite wheel calculation, not a consecutive-prime assertion.

| Cutoff | Maximal product | All maximizing lengths |
|---|---:|---|
| 18–20 | 84,934,656 | 173–211 |
| 21–25 | 150,994,944 | 173–208 |

One attaining span-18 packing uses 16 binary, four ternary, and two quaternary factors. One attaining span-21 packing uses 16 binary, two ternary, and four quaternary factors. Thus the exact gain is (4/3)^2 = 16/9, not a new independent register on top of the old optimum. The new witness takes span-21 factors at 235–256 and 340–361, and keeps span-18 quaternaries at 277–295 and 382–400. All five marked primitive groups at span 21 use the same raw list: 335424, 353424, 515424, 533424. Counts can repeat a physical start because the initial four-entry difference state need not be the same.

## The physical spacing is forced by small primes

Both quaternary factors put the same four length-three prefixes over half-span 11. The suffix 34 yields span 18; the suffix 424 yields span 21. Their unions of partial positions, including both endpoints, are respectively
`{0,3,5,6,8,11,14,18}` and `{0,3,5,6,8,11,15,17,21}`. At start span s, each visited integer is 527+2(s+t). In each union the offsets occupy all but one residue class modulo each of 3, 5, and 7. Consequently the complete four-way raw list has just one possible physical class modulo 105: 67 for span 18, 25 for span 21. Modulo 11 the first union excludes six phases and the second excludes seven. Their surviving starts in one 1155 period are respectively 172,277,382,697,907 and 235,340,445,1075. The marked census in the frame realizes all listed starts below 625, with the multiplicities described above. This explains the repeated 105 spacing independently of difference dynamics; whether those starts participate in an optimal packing still requires the marked states.

## Replay

Run the linked JavaScript with the local enumeration bound changed from `u+y<=18` to `u+y<=25`. Change `function run(K)` to `function run(K,bank=P)` and its `for(let x of P)` to `for(let x of bank)`. Drop the original verification block or append:

```js
for(let K=18;K<=25;K++){
 const A=run(K), B=run(K,groups), first=173, last=K<21?211:208;
 const target=[K<21?"84934656":"150994944",
               Array.from({length:last-first+1},(_,i)=>first+i)];
 if(JSON.stringify(A)!==JSON.stringify(target)||JSON.stringify(A)!==JSON.stringify(B))
   throw Error("frontier "+K);
}
const census=[0,2,5,11,10,0,11];
for(let k=19;k<=25;k++)
 if(P.filter(g=>g.to-g.from===k).length!==census[k-19]) throw Error("census "+k);
```

The unsplit local-group DP and the primitive-only DP agree on the full length sets, not just the scalar optimum.
