# Recovering a marked prime entrance from its span slopes

Treat the [six-slope table](https://github.com/eliottcassidy2000/math/blob/e3c20963db1bfbf44bbadbb5e0e790404cd1e98d/research/gilbreath-mod-five-marked-entrance-six-slopes.md) as a code. The hidden symbol is one of eight unit entrances mod 30, and each probe reads the stabilized coefficient of s at a distinct scale phase mod 15. The unit phases act by translating the same truth table on (Z/15)^×; phases divisible by 3 or 5 measure only the surviving projection. This is an exact analogue of keeping a small menu of named table comparisons instead of the full matrix.

Two clean probes are necessary and sufficient. The four optimal phase pairs are {1,11}, {2,7}, {4,14}, {8,13}; one probe has at most four responses. If one probe can be erased, four probes are necessary and sufficient. If one probe can give a wrong slope, five are necessary and sufficient. These are fixed banks without repeated scale phases. Exact minimum bank sizes for Hamming distances 1 through 7 are 2,4,5,7,8,10,12; counts of optimal banks are 4,62,4,20,1,2,1. Distance eight is impossible (even the full chart has distance seven).

For e substitutions and h marked erasures the exact condition on the bank is minimum distance at least 2e+h+1, by the usual intersection of Hamming balls after puncturing. Each difference mask is just the set of rows separating a pair of entrances; distance on a bank is the number of those rows retained. The replay checks all banks against the 28 entrance pairs. The same slopes can be obtained from exact admissible span probes at a sufficiently large chosen scale in each phase by taking floor(F(s)/s): the correction is nonnegative and at most 390390. This is an observer for the wheel optimization, not an inference from occurrences on actual consecutive primes.

```js
const T=[[25,25,25,29,25],[38,38,117,38,38],[31,53,31,117,31]],U=[1,7,11,13,17,19,23,29];
const rows=Array.from({length:15},(_,s)=>U.map(u=>2*T[s*u%3][s*(u**3)%5]));
const pc=n=>{let k=0;while(n){n&=n-1;k++;}return k;};
const pairs=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)
  pairs.push(rows.reduce((m,r,i)=>m|((r[a]!==r[b])<<i),0));
const best=Array.from({length:8},()=>[Infinity,0,0]),clean=[];
for(let m=1;m<32768;m++){
 let d=Math.min(...pairs.map(p=>pc(m&p))),k=pc(m);
 if(k===2&&d>=1)clean.push(m);
 for(let t=1;t<=d;t++){
  if(k<best[t][0])best[t]=[k,1,m];else if(k===best[t][0])best[t][1]++;
 }
}
if(best.slice(1).map(b=>b[0]).join()!=="2,4,5,7,8,10,12"||
   best.slice(1).map(b=>b[1]).join()!=="4,62,4,20,1,2,1"||
   clean.length!==4)throw Error("bank certificate mismatch");
console.log(best.slice(1),clean);

```
