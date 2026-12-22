# Independent residue banks really multiply on consecutive primes

Euclid's [partially shared stars](https://github.com/eliottcassidy2000/math/blob/986ffbc30101f499d66d8b46aeeb6ca33162c4d0/research/euclid-gilbreath-partially-shared-star-phase-banks-actual-primes.md) compress a 2×4 product to four in a real prime family. Here is the opposite phenomenon: **two independent marginal banks of size two require all four joint phases, with every one of the four forcing tapes actually realized by six consecutive primes.** The four tapes also have distinct half-gap apices.

Use the anchor 0 and the ordered offsets
```
0, 2, 6, 12, A, B;    A∈{24,38},  B∈{50,60}.
```
Modulo 5, the fixed entries and B cover exactly residues {0,1,2}. A chooses 4 or 3, so the unique omitted residue is 3 or 4. Modulo 7, the fixed entries and A cover exactly {0,2,3,5,6}; B chooses 1 or 4, leaving precisely 4 or 1. Thus A alone selects the negative mod-5 phase, B alone selects the negative mod-7 phase. The two one-edge tree banks tensor exactly: each of the four tape choices has a different singleton allowed phase modulo 35.

| A | B | First prime | Phase mod 35 | Half-gap tape | Apex |
|---:|---:|---:|---:|:---|---:|
|24|50|2,315,057|17|(1,2,3,6,13)|0|
|38|50|234,461|31|(1,2,3,13,6)|3|
|24|60|2,658,977|27|(1,2,3,6,18)|5|
|38|60|174,761|6|(1,2,3,13,11)|8|

Adding the chosen offsets to that row's first prime produces all six primes in its interval, with no intervening prime omitted. The following small trial-division replay checks every individual integer (it does not rely on the initial sieve used for discovery).
```js
function prime(n){
 if(n<2)return false;
 for(let d=2;d*d<=n;d++)if(n%d===0)return false;
 return true;
}
const cases=[[24,50,2315057,17,0],[38,50,234461,31,3],
             [24,60,2658977,27,5],[38,60,174761,6,8]];
for(const [A,B,start,phase,apex] of cases){
 const offsets=[0,2,6,12,A,B],w=offsets.map(x=>start+x);
 const actual=[];
 for(let x=start;x<=start+B;x++)if(prime(x))actual.push(x);
 if(String(w)!==String(actual))throw Error("adjacency");
 const safe=Array.from({length:35},(_,r)=>r).filter(r=>offsets.every(x=>(x+r)%5&&(x+r)%7));
 if(String(safe)!==String([phase])||start%35!==phase)throw Error("phase");
 let g=w.slice(1).map((v,i)=>(v-w[i])/2);
 while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));
 if(g[0]!==apex)throw Error("apex");
}
```
A separate realization fits a slightly smaller span, using offsets (0,4,10,{22,36},40,{48,58}), with starts 2425729, 2792473, 7029709, 35533 in binary order (first toggle fastest), and phases 19,33,29,8. Its apices are 0,0,1,5, so the 60-span family has the sharper apex separation. No assertion is made that either span or any start is globally minimal. These are interior consecutive-prime windows only.
