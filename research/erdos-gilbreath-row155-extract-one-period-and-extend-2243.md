# Extracting a full period from the exact 2240 bank

The [literal exact 4,256-mask uniform bank at distance 2,240](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md) contains a **76-mask uniform distance-40 subbank**. Removing it leaves exactly 4,180 distinct balanced masks, with distance 2,200 on all 190 pairs. This splits the actual ceiling bank into periods 1+55; it does not partition the remainder into 55 small blocks.

To find the subbank I relabeled earlier 76-mask seeds and used affine square trades with the published Gram-preservation rule. A trade replaced a+U by a+v+U, with U of dimension two, and chose v from the annihilator of all observed differences in U⊥. The objective was simply to reduce the number of masks outside the exact bank. The literal list and pair check below are independent of the search.

## Adjacent minimum-distance upgrades without rereads

The [4,261-read balanced bank at distance 2,242](https://github.com/eliottcassidy2000/math/blob/be255172a60cebad40f9d4d3c97ee854f207aefb/research/heraclitus-gilbreath-row155-exact-2241-and-2242-distinct-reads.md) is obtained from the same exact bank by replacing mask 24093 with 17981, 3559, 31771, 4859, 24213 and appending 9650. Appending **18941, 27362, 29388, 2142** then gives distance 2,243 with **4,265** distinct balanced reads. Appending their XOR 22925 gives distance 2,244 with **4,266**. The counting and parity lower bounds are 4,263 and 4,264, respectively; this does not claim those full optima.

There is a five-word obstruction to reaching those next distances by merely appending too few reads to the distance-2,241 bank (before adding 9650). On the word indices A={13,17} and B={14,15,18}, every cross pair has distance exactly 2241 and every same-shore pair exactly 2242. A move to 2243 therefore needs three distinct B labels at distance at least two from both distinct A labels. In the binary 3-cube two distinct vertices have at most two common vertices at distance at least two, as can be checked at representative distances 1,2,3. So three appended bits cannot work, even as arbitrary Boolean queries. For a move to 2244, four appended bits would need cross distance at least three and same-shore distance at least two. Two vertices at distance at least two in the 4-cube have at most two common vertices at distance at least three (complement both centers and count the intersection of radius-one balls). Thus four appended bits also fail in that model. These local obstructions allow trade-outs or entirely new banks.

## Replay
```js
// Set hex to the literal witness block in the pinned ceiling-bank note.
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const M=hex.replace(/\s/g,"").match(/.{4}/g).map(x=>parseInt(x,16));
const sub=[8943,24048,28006,12407,5927,15529,16558,27678,19487,23238,29426,26189,16048,23667,31497,6744,18921,26472,11752,26321,16236,5534,2940,28925,26142,13762,13515,27094,7373,10578,10917,2767,25925,1463,21383,10180,7978,12890,15515,17635,18154,17330,18876,31114,28987,10998,21385,2387,20209,22338,1214,8035,10329,27179,31364,28981,12654,4477,10133,10033,29740,23588,31282,21468,20953,15239,23623,2863,27041,5816,4725,20316,24085,26395,15764,3995];
const B=new Set(M), T=new Set(sub);
const p=x=>{let t=0;for(;x;x&=x-1)t^=1;return t;};
const pairs=C.flatMap((x,i)=>C.slice(0,i).map(y=>x^y));
function verify(L,len,d,uniform){
 if(L.length!==len||new Set(L).size!==len||
    L.some(m=>C.reduce((s,x)=>s+p(x&m),0)!==10))throw Error("inventory");
 const dists=pairs.map(x=>L.reduce((s,m)=>s+p(x&m),0));
 if(Math.min(...dists)!==d||(uniform&&Math.max(...dists)!==d))throw Error("distance");
}
if(sub.some(m=>!B.has(m)))throw Error("not contained");
verify(sub,76,40,true);
verify(M.filter(m=>!T.has(m)),4180,2200,true);
const high=M.filter(m=>m!==24093).concat([17981,3559,31771,4859,24213]);
const extra=[18941,27362,29388,2142];
if(extra.reduce((a,b)=>a^b,0)!==22925)throw Error("parity");
verify([...high,9650,...extra],4265,2243,false);
verify([...high,9650,...extra,22925],4266,2244,false);
const A=[13,17],R=[14,15,18];
for(const i of [...A,...R])for(const j of [...A,...R])if(j<i){
 const cross=A.includes(i)!==A.includes(j), x=C[i]^C[j];
 if(high.reduce((s,m)=>s+p(x&m),0)!==(cross?2241:2242))throw Error("five-word pattern");
}
```

These are finite exact coding results; they do not establish prime renewal.
