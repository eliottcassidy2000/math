# The top 99 minimum-distance budgets with distinct balanced row-155 reads

**FINITE-EXACT.** For 2932 ≤ d ≤ 3030, the shortest bank of distinct balanced physical XOR types on the row-155 words with minimum distance at least d has length

    5982 - 3(3030-d).

At d=3030 its 5982 cuts are **uniquely forced** in the normalized logical coordinates. This is a *minimum* distance result; it does not impose equal distances. [Weil's four-pair capacity certificate](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md) gives the separate equal-distance upper bound 2240. The gap between these models is real.

## Lower bound from a single parity relation

All 6004 balanced cuts have distance at least 3030, with equality for six pairs. Their six distinct XOR differences, in the stored coordinates, are F=(80,128,1024,1216,16448,16464). Direct XOR of the six is zero, so a cut which separates any bottleneck pair separates at least two of these six pairs. There are exactly 22 balanced masks separating none. At desired minimum distance 3030-t, each bottleneck pair can lose at most t of its separating cuts. Therefore at most 22+3t cuts can be deleted. At t=0, every removable cut is in the 22-mask annihilator, so attaining the bound determines the bank uniquely.

## Attainment using only zero and two hits

Delete the 22 masks in the annihilator, then delete successive packets of three masks whose two-hit supports partition the six bottleneck tests. This spends exactly one hit per test per packet. The other pairs start with at least 67 more separating cuts than 3030, but they also need to be tracked: a packet can cost up to three on another pair. The replay checks 98 packets, giving the full stated range. They were found by cycling through the 15 matchings of the six tests and penalizing damage on pairs nearest their own caps; the proof uses the listed exact masks, not a heuristic success assumption.

The arithmetic tensor input is the named restriction to six bottleneck coordinates (their parity relation), not just a histogram of distances. No inference about infinite prime renewal or unrestricted unbalanced reads follows.

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const F=[80,128,1024,1216,16448,16464];
const M=[2863,4911,6447,6703,6958,9007,10543,10799,11054,12591,12847,13102,14383,14638,14894,15119,15139,15141,15143,15145,15147,15149,19398,16131,31491,31517,16269,28761,15131,15237,1883,15125,15243,15476,31507,16259,19318,28905,16141,31501,30826,16289,31521,17221,16267,31493,17259,16261,31499,31509,30964,16139,31537,17371,16161,15123,14580,16133,31515,15245,31866,18245,17365,853,30922,31834,14426,18277,1013,17269,31850,14586,30842,17349,1877,17237,31818,14554,30810,17381,18293,885,30794,30970,15482,17253,981,18261,30954,23930,14458,26181,25301,8789,22858,6618,23898,31844,8957,30836,18283,17403,891,30788,30932,15444,17355,18267,859,30948,31860,14452,17387,1915,17275,31812,14548,30804,18251,987,17243,30820,23028,7540,25323,26235,8827,22852,22996,7508,26187,25307,8795,22884,6644,23924,25315,9851,25203,23884,23004,6492,25155,8915,26195,22892,23036,7548,25187,8947,26227,22988,7516,22876,26179,25299,8787,23916,6650,22908,25317,26229,8821,22986,7514,22874,25157,8917,26197,23914,23034,6522,25189,25333,9845,21450,7506,21338,26829,27741,10333,23906,6642,22898,25197,25341,9853,22850,5074,22354,25195,25339,9821,22980,11636,22868,22755,5755,25211,27972,27092,10580,21195,22107,4699,28004,10740,26996,22123,21243,4731,27084,27988,6484,25163,8923,26203,21476,22133,6516,28010,10746,27002,21061,21205,5717,22978,11610,22866,25325,26237,8829,22882,23026,7538,26189,8925,25181,23619,6355,22611,25452,9212,26492,23010,23922,6514,25165,19165,5725,25923,25043,8531,24172,6908,23164,26723,26867,11379,22348,29148,4956,27202,10962,28242,20973,5501,20861,22370,5106,21362,26701,26845,11357,28226,27346,10834,20845,4605,21885,20963,21875,4467,27340,11868,27228,25538,26450,9042,23661,6397,22653,19043,19187,3699,29132,30044,12636,29763,12499,28755,19308,19452,3964,29154,30066,12658,20045,2781,19037,19011,19155,3667,30060,12796,29052];
const bit=x=>{let n=0;for(;x;x&=x-1)n^=1;return n};
const S=[...new Set(W.flatMap((x,i)=>W.slice(0,i).map(y=>x^y)))];
const all=Array.from({length:32768},(_,m)=>m).filter(m=>W.reduce((s,x)=>s+bit(x&m),0)===10);
const A=new Set(all), dist=S.map(x=>all.reduce((a,m)=>a+bit(m&x),0));
if(all.length!==6004||new Set(M).size!==316||M.some(m=>!A.has(m)))throw Error("cuts");
if(F.reduce((a,x)=>a^x,0)!==0||Math.min(...dist)!==3030||
   S.filter((_,i)=>dist[i]===3030).sort((a,b)=>a-b).join()!==F.join())throw Error("weak positions");
const zero=all.filter(m=>F.every(x=>!bit(m&x)));
if(zero.length!==22||!M.slice(0,22).every(m=>zero.includes(m)))throw Error("kernel");
for(let j=0;j<M.length;j++){
 const m=M[j];S.forEach((x,i)=>dist[i]-=bit(x&m));
 if(j>=21&&(j-21)%3===0&&Math.min(...dist)!==3030-(j-21)/3)throw Error("distance");
}
```
