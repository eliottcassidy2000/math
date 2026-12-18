# Exactly six chunks for the nine wheel-eligible cap-42 addresses

The [seven-chunk result for all 195 addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/fcbe271edba6a742f0b8b2d8eb37b160fbc79ada/abstract-concepts/gilbreath-cap42-seven-chunk-square-cube-selector.md) leaves open what happens if we only ask for the nine addresses that pass the 3, 5, 7, 13 prime wheel. The exact minimum is **six base-64 chunks**, with no restriction on the suffix and with carries allowed in the lower-bound census. At most five chunks can cover **eight** eligible addresses with one common profile of all 32 histograms. In fact, the two endpoint shifts alone block a five-chunk nine-address selector.

The shifts are H=(0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294), from the two tied minimum-gap shapes. Modulo 4095 the eligible residues in ascending order are (449,659,1289,1814,2024,2654,3179,3389,4019). In that order an explicit bank is:

    44075591099, 46558873019, 63485531579, 65936557499, 60855162299, 19243632059, 28705822139, 32111625659, 32080659899

The common low two chunks have value 1467. All sixteen shifts stay inside those two chunks. The upper four chunks share both digit inventories; the replay checks all actual, unpadded histograms directly. The lower bound does not freeze these chunks, or even require no carry.

## Exact replay

For the lower bound, enumerate all odd n<64^5 in the nine eligible residues. Filter by cumulative base-4 and base-8 histogram key at shifts 0 and 294 first, then by the other shifts. At every filter keep only classes whose residue mask still contains at least the target number of addresses. Equality of more histograms only refines classes, so discarding them is safe. The first two stages retain 158,908 and 0 words for a nine-address target. For eight addresses the completed scan leaves 30 words in one profile, missing 2654. No primality is claimed for either bank.

```js
const H=[0,294,2,150,152,194,200,222,228,270,42,54,68,80,120,144];
const L=Array.from({length:4095},(_,i)=>i)
 .filter(x=>[3,5,7,13].every(p=>H.every(h=>(x+h)%p)));
const expected=[449,659,1289,1814,2024,2654,3179,3389,4019];
if(String(L)!==String(expected))throw Error("wheel");
function digitKey(x,b,offset){
 let h=0;while(x){h+=16**(offset+x%b);x=Math.floor(x/b)}return h;
}
const key=x=>digitKey(x,4,0)+digitKey(x,8,4);
const N=[44075591099,46558873019,63485531579,65936557499,60855162299,19243632059,28705822139,32111625659,32080659899];
if(N.some((n,i)=>!(n%2)||n<64**5||n>=64**6||n%4095!==L[i])
 ||H.some(h=>[4,8].some(b=>new Set(N.map(n=>(n+h).toString(b).split("").sort().join(""))).size!==1)))throw Error("six-chunk bank");

const W=Array.from({length:64},(_,x)=>[x&3,x>>2&3,x>>4&3,4+(x&7),4+(x>>3)]
 .reduce((s,i)=>s+16**i,0));
const T=W.map((_,x)=>key(x));
function fast(x){let h=0;while(x>=64){h+=W[x%64];x=Math.floor(x/64)}return h+T[x]}
function pop(n){let s=0;while(n){n&=n-1;s++}return s}
function scan(quota){
 let C=[],m=new Map(),checks=[];
 function stream(f){for(let i=0;i<L.length;i++)for(let n=L[i]+(L[i]%2?0:4095);n<64**5;n+=8190)f(n,i)}
 stream((n,i)=>{const k=fast(n);m.set(k,(m.get(k)||0)|(1<<i))});
 stream((n,i)=>{const k=fast(n);if(pop(m.get(k))>=quota)C.push([n,i,String(k)])});
 checks.push(C.length);
 for(const h of H.slice(1)){
   m=new Map();const ext=([n,i,k])=>k+":"+fast(n+h);
   for(const t of C){const k=ext(t);m.set(k,(m.get(k)||0)|(1<<t[1]))}
   C=C.flatMap(t=>{const k=ext(t);return pop(m.get(k))>=quota?[[t[0],t[1],k]]:[]});
   checks.push(C.length);if(!C.length)break;
 }
 return {checks,C};
}
const A=scan(9),B=scan(8);
if(String(A.checks)!=="158908,0"||B.C.length!==30||
 new Set(B.C.map(t=>t[2])).size!==1||B.C.some(t=>t[1]===5))throw Error("five-chunk census");
```

The packing base 16 is exact here: for n<64^5 every base-4 count in n+h is at most 15, including spill. The six-chunk witness compares the actual digits directly; neither collisions of histograms nor merely distinct representatives count as primality evidence. This closes the finite compression question, not the realization of consecutive primes or the Gilbreath left wall.
