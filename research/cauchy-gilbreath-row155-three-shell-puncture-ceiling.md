# Three shells force the upper-end distance budget to bend

On the finite row-155 language, with **distinct balanced** XORs, the minimum length is exactly `5982-3t` at distance `3030-t` for every integer `0<=t<=100`. This extends the [first 98 losses](https://github.com/eliottcassidy2000/math/blob/64729044c9a72fcc5b102ff45a5a4ec59c3ebb3e/research/lagrange-gilbreath-row155-simple-balanced-top-99-distances.md) by two. But **that formula is impossible for every t≥117**: in particular at distance 2913 the lower bound rises from 5631 to at least 5632. The first departure occurs at a loss between 101 and 117 inclusive.

To meet the old bound, we have to delete precisely the 22 masks which spare the six weakest pairs and another 3t masks which each hit exactly two of those pairs. This is equality in the weak-pair counting argument, so there is no other deletion pattern that attains that length.

Give weight three to each pair at full-bank distance 3097 and weight one to each at 3119 or 3124. The total weight is 104. The entire shell allowance is then 104t+7976. The forced 22 masks spend 1904 units. Each two-hit mask spends at least 52, so an equality bank would need 1904+156t≤104t+7976, i.e. 52t≤6072. The conclusion does not rely on finding a matching or a greedy order. The upper-end minimum-distance problem differs from the [equal-distance capacity problem](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md); the transferable idea is to weight additional pair constraints after the primary count becomes tight.

The literal deletion order and shell inventory are independently replayable below. This is not a claim about unbalanced reads or infinite prime renewal.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400],F=[80,128,1024,1216,16448,16464];
const M=[2863,4911,6447,6703,6958,9007,10543,10799,11054,12591,12847,13102,14383,14638,14894,15119,15139,15141,15143,15145,15147,15149,29282,12531,30074,18765,3036,20053,29420,13437,28797,18883,20306,2898,31844,17373,861,20043,10483,22643,21442,5970,25426,28012,30940,14428,25923,25075,8563,21101,21245,5757,27362,11890,27250,26956,10716,27996,23619,22739,6227,18285,5116,21372,20963,21875,4467,25165,25309,9821,22892,6652,23932,29378,13906,29266,20322,19442,2930,26829,11357,26717,28739,12499,29779,22380,23292,6780,19298,3058,20338,25037,9565,24925,23148,6908,24188,29763,29138,12626,19171,3699,19059,30028,25053,8541,25325,9853,25213,22850,6610,23890,23884,8947,22876,25187,6876,26227,19821,18941,2429,29250,12754,30290,29388,13916,18803,18915,3443,21085,27116,28028,10620,22083,4819,27218,21069,21213,5725,28002,29170,12658,19011,19155,3667,29036,10748,30076,19149,20061,2653,29154,13682,29042,27715,21500,10323,21356,17363,6012,31820,14556,30812,18275,22771,883,25069,25981,8573,23106,27346,7762,28899,29811,2908,19404,20316,6269,25410,9170,26450,23661,22781,12413,22755,7283,22898,26444,9180,25181,15123,16269,4435,27970,27090,10866,21229,22141,4701,31517,15235,21843,27084,16137,31497,25315,16135,31495,22984,11898,27258,17381,5461,20821,30918,11894,27254,29416,27737,4441,20939,5499,20859,27364,11860,27220,15133,15245,6006,31507,16259,18811,31509,16267,29044,20075,2811,27226,21829,4565,20853,31537,16289,29274,27082,16133,31499,19173,28244,10836,29130,21883,12666,21221,11349,19029,19402,26490,2938,28901,30036,12628,22731,7291,22651,15129,15239,10068,31511,16265,25179,19300,3060,20340,28747,12507,29787,20324,19444,2421,29258,29402,13914,25061,16161,31521,18887,16131,31491,22761,16141,31501,15131,15237,3451,30276,13012,29300,19819,2555,18779,31513,16263,28789,15153,15265,13940,15127,15241,3930,15125,15243,7253,25418,25562,10106,22629,22773,13397,19274,19418,3962];
const p=x=>{let a=0;for(;x;x&=x-1)a^=1;return a};
const S=C.flatMap((x,i)=>C.slice(0,i).map(y=>x^y)); // count actual pairs
const A=Array.from({length:32768},(_,m)=>m).filter(m=>C.reduce((s,x)=>s+p(x&m),0)===10);
const D=S.map(x=>A.reduce((s,m)=>s+p(x&m),0));
const f=m=>F.reduce((s,x)=>s+p(x&m),0);
const zero=A.filter(m=>f(m)===0);
const wt=D.map(d=>d===3097?3:d===3119||d===3124?1:0);
const read=m=>S.reduce((s,x,i)=>s+wt[i]*p(x&m),0);
if(A.length!==6004||F.reduce((a,x)=>a^x,0)||D.filter(x=>x===3030).length!==6||
 F.some(x=>D[S.indexOf(x)]!==3030)||zero.length!==22||Math.min(...D)!==3030)throw Error("base");
if(wt.reduce((a,b)=>a+b,0)!==104||
 wt.reduce((s,w,i)=>s+w*(D[i]-3030),0)!==7976||
 zero.reduce((s,m)=>s+read(m),0)!==1904||
 Math.min(...A.filter(m=>f(m)===2).map(read))!==52)throw Error("shell");
if(new Set(M).size!==322||M.length!==322||M.some(x=>!A.includes(x))||
    M.slice(0,22).some(x=>f(x)))throw Error("puncture");
for(const m of M){const j=M.indexOf(m);for(let i=0;i<S.length;i++)D[i]-=p(m&S[i]);
 if(j>=21&&(j-21)%3===0&&Math.min(...D)!==3030-(j-21)/3)throw Error("distance");
}
```
