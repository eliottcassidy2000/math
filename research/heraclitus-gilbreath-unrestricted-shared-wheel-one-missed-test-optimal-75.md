# An optimal 75-test shared wheel survives any one missed test

Use the same 191 named local Gilbreath seams and rooted 262,144-gap prefix as [the sharp 23-test unrestricted shared certificate](https://github.com/eliottcassidy2000/math/blob/d371cdfae66f7f3b7a4f03417b75d6a58f37eb31/research/lagrange-gilbreath-optimal-shared-wheel-191-seams-unrestricted-seed.md). The local problem retains the two endpoint primes, half-gap bands and parities. The rooted one retains only the bands, parities and starting prime; no interior or final prime and no exact heights are supplied. Allow deletion of any one distinct prime test, **including 3**. The exact joint minimum is **75 primes**, and the smallest possible largest prime is **6,521,833**. The [older 71-test result](https://github.com/eliottcassidy2000/math/blob/45f80fbd8fd2b0ee94e8a49c18f9293666d86a0e/research/littlewood-gilbreath-joint-local-rooted-panel-one-missed-test.md) uses a rooted two-edit corpus already screened by mod 3, so it is not a robust certificate for the unrestricted problem.

## Lower bound: four new obligations exposed by loss of 3

The following four actual-band alternatives each have two neighboring and opposite edits, so they retain the endpoint. All changed candidate positions are listed; every other position is a genuine prime. Each alternative changes the integer row 110 (while the normalized left wall is unaffected).

| Edited zero-based sites | Changed candidate position | Entire rejecting prime list | Changed seed cells |
|---|---:|---|---:|
| 149684, 149685 | 2,010,717 | 3, 74471 | 3 |
| 224632, 224633 | 3,116,973 | 3, 401, 2591 | 4 |
| 224668, 224669 | 3,117,507 | 3, 1039169 | 8 |
| 224669, 224670 | 3,117,519 | 3, 346391 | 2 |

The first list already appears in [Gauss's unconditional lower bound](https://github.com/eliottcassidy2000/math/blob/7ac17f88ddb02ad11702934bbe01e9e97965a648/research/gauss-gilbreath-nine-test-panel-sharp-1409-cutoff.md). The other three were isolated when symbolically dropping 3 from candidate robust panels, then checked as single adjacent swaps with direct absolute-difference replay. In factorized form the positions are 27·74471, 3·401·2591, 3·1039169 and 9·346391.

Every complete two-prime rejection list forces both its primes for one-miss tolerance. The 50 mandatory primes from the previous joint lower bound now increase to **53** (adding 74471, 1039169 and 346391). Removing these mandatory primes from all lists leaves the same fifteen pairwise disjoint residual lists of total demand 21 exhibited in the prior joint proof. The new residual list {401,2591} is disjoint from all fifteen and demands one further test, giving **53+22=75**. The shared local witness with complete list {3,6521833} makes the maximum prime at least 6,521,833.

## Upper bound and independent replay

Use the 71-prime exact panel from the earlier joint paper, plus **401, 74471, 346391, 1039169**. It continues covering all local witnesses twice by monotonicity. For the rooted part, the panel contains [Shannon's nine- and ten-prime exact unrestricted subpanels](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md). If the omitted test is outside their intersection {3,5,13,47,67,761,1223}, one proved subpanel survives. For these seven tests, use the [independent linked-wheel decision diagram](https://github.com/eliottcassidy2000/math/blob/d371cdfae66f7f3b7a4f03417b75d6a58f37eb31/research/lagrange-gilbreath-optimal-shared-wheel-191-seams-unrestricted-seed.md). In the six cases other than 3 it suffices, conservatively, to keep only the old 71 plus 74471 before removing the designated test. When removing 3, replay the full 75 minus 3. The number of nonconstant raw cells / row-90 cells / row-100 cells in the seven runs is:

| Missed prime | Raw | Row 90 | Row 100 |
|---:|---:|---:|---:|
| 3 | 50112 | 59 | 14 |
| 5 | 32737 | 44 | 15 |
| 13 | 23975 | 33 | 5 |
| 47 | 20441 | 22 | 5 |
| 67 | 20116 | 33 | 11 |
| 761 | 19438 | 35 | 7 |
| 1223 | 19424 | 22 | 5 |

All seven checks return zero nonconstant cells at row 110, safe leading wall throughout, and fully binary row 112. This is an unrestricted candidate-path check for the finite fixture, not a two-edit check or a proof of renewal.

```js
// Read F from Hadamard's local census and R from Littlewood's exact rooted lists.
// The 15 prior residual indices are unchanged in the ordered concatenation.
const U=F.concat(R,[[3,74471],[3,401,2591],[3,1039169],[3,346391]]);
const forced=new Set(U.filter(a=>a.length===2).flat()),used=new Set();
let residual=0;
for(const i of [608,288,252,146,549,327,302,197,586,416,610,606,609,362,291,616]){
 const A=U[i].filter(p=>!forced.has(p)),r=2-(U[i].length-A.length);
 if(r<1||A.some(p=>used.has(p)))throw Error("disjoint residual demands");
 for(const p of A)used.add(p);residual+=r;
}
if(forced.size!==53||residual!==22)throw Error("sharp lower bound");

// Use build() as defined in the linked Lagrange decision-diagram replay.
const panel=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,67,71,107,113,179,193,223,229,313,317,367,383,401,439,761,859,1223,1237,1259,1409,1567,2137,2153,2549,2593,2791,2857,4751,10723,17903,21871,31541,41911,59659,74471,75821,84913,85439,98869,129671,154667,232003,269749,274187,310867,346391,660503,681997,689629,694391,844523,1039169,1503037,1556371,1704919,2291801,2433727,3913093,6521833];
const smaller=panel.filter(p=>![401,346391,1039169].includes(p)),mdd=build();
if(panel.length!==75||panel.at(-1)!==6521833)throw Error("panel size");
for(const p of [3,5,13,47,67,761,1223]){
 const v=mdd((p===3?panel:smaller).filter(q=>q!==p));
 if(v.stats.find(r=>r[0]===110)[1]!==0||v.stats.find(r=>r[0]===112)[1]!==0)
  throw Error(JSON.stringify(v));
}
```

Two missed tests are impossible in this joint model, even with no bound on panel size, because the local witness with exactly two available rejecting primes could lose both.
