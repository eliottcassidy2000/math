# Sharp cap profile of actual depth-three prime runs through 10^10

For starts at or below ten billion, the maximum number of consecutive positive multiples of three in the third difference row of the consecutive-prime half-gaps is:

| Half-gap cap | Exact maximum | Number attaining the maximum |
|---:|---:|---:|
|6|6|10|
|7|8|2|
|8|9|1|
|9|9|1|

In particular raising the cap from six to seven skips from six to eight; it does not merely follow a length bound linear in the cap. The cap-eight and cap-nine statements share the [unique length-nine witness](https://github.com/eliottcassidy2000/math/blob/7547d5db2c911283f3a6663ca506ed9b366807be/research/weil-gilbreath-cap-nine-sharp-nine-through-ten-billion.md), which uses largest half-gap eight. For cap seven no length nine can occur by that uniqueness proof. The two length-eight witnesses at cap seven start at 456792191 and 4771759919. At cap six there is no length seven: every one of the five fully prime-selected seventh-row candidates skips an intervening prime. There are exactly ten length-six occurrences at cap six, first at 5238011. Counts refer to starting primes.

### Complete checks

Use the catalog, scan, and classify definitions from the [length-nine replay](https://github.com/eliottcassidy2000/math/blob/7547d5db2c911283f3a6663ca506ed9b366807be/research/weil-gilbreath-cap-nine-sharp-nine-through-ten-billion.md), omitting its driver. Generate all three residue lanes for each test. At lengths above six the wheel already makes lane two empty; for length six the cap independently empties it. In the shared-address grouping inside scan change the hard-coded overlap threshold from 12 to `L+3` (pass L as an additional argument to scan). Use the same phase bounds 10008 through 10^10 and selected-site sieving through 3000. Smaller starts are covered by the direct check in the parent, with maximum four even for cap nine.

```js
const expected=[
 {
  "k": 7,
  "L": 8,
  "raw": 76,
  "groups": 20,
  "classes": 2394482,
  "stripes": 3596921,
  "residual": 320,
  "composites": 315,
  "allPrime": 5,
  "actual": [
   [
    "456792191",
    "45154515673"
   ],
   [
    "4771759919",
    "64272427246"
   ]
  ]
 },
 {
  "k": 6,
  "L": 7,
  "raw": 32,
  "groups": 12,
  "classes": 1078272,
  "stripes": 1190644,
  "residual": 254,
  "composites": 249,
  "allPrime": 5,
  "actual": []
 },
 {
  "k": 6,
  "L": 6,
  "raw": 86,
  "groups": 40,
  "classes": 4138356,
  "stripes": 5260701,
  "residual": 2359,
  "composites": 2315,
  "allPrime": 44,
  "actual": [
   [
    "456792191",
    "451545156"
   ],
   [
    "5238011",
    "451545156"
   ],
   [
    "3175130891",
    "451545156"
   ],
   [
    "9318297011",
    "451545156"
   ],
   [
    "6851879977",
    "651545156"
   ],
   [
    "9391755467",
    "663666366"
   ],
   [
    "1778118007",
    "663666366"
   ],
   [
    "5658477233",
    "345154515"
   ],
   [
    "4034348767",
    "515451545"
   ],
   [
    "1576952527",
    "651545156"
   ]
  ]
 }
];
for(const E of expected){
 const {k,L}=E;
 let rows=[0,1,2].flatMap(r=>catalog(L,r)).filter(([w])=>[...w].every(c=>+c<=k));
 for(const p of [13,17,19,23])rows=rows.filter(([w])=>{let q=0;const s=new Set([0]);for(const c of w){q+=+c;s.add(q%p);}return s.size<p;});
 const G=scan(rows,10008n,10000000000n,3000,()=>{},L);
 const R=classify(G);
 const got={k,L,raw:rows.length,groups:G.length,classes:G.reduce((a,b)=>a+b.classes,0),
    stripes:G.reduce((a,b)=>a+b.afterTwo,0),residual:G.flatMap(a=>a.live).length,
    composites:R.composites.length,allPrime:R.allPrime.length,
    actual:R.allPrime.filter(a=>a[3].length===0).map(a=>[a[0],a[1]])};
 if(JSON.stringify(got)!==JSON.stringify(E))throw Error(JSON.stringify(got));
}
```

These caps and the start-height boundary are hypotheses. In particular, the finite profile is not a uniform run bound, a Cramér-scale gap estimate, or a step that removes the 2-anchored Gilbreath guard.
