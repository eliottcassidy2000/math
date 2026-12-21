# Exact row-155 costs for distances 1 and 2 modulo 40, beyond the first block

For the 20 row-155 words, the minimum number of fixed physical XOR reads at distance 40k+1 is **76k+4 for every k≥1**. At distance 40k+2 the optimum is **76k+5**. (For k=0, the optima are 5 and 6.)

[Hardy's obstruction](https://github.com/eliottcassidy2000/math/blob/5f2c2a5e9fa2537fb083d9eb58cbedb17b201938/research/hardy-gilbreath-row155-two-four-spaces-new-residue-obstruction.md) gives the lower bound 76k+4 at odd distance. The XOR of the entire bank as an extra coordinate turns odd minimum d into even minimum d+1; puncturing any one coordinate proves the exact converse for the optimum. It remains to give 80 reads at distance 41.

In [the uniform 76-read bank](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md), delete mask 847 and insert the five masks
  
    25965, 4911, 11081, 1991, 15792.
    
Within either deleted shore the replacement must separate pairs at least once; across the deleted shores it must separate them at least twice. That is realized by placing the two shores in separated subsets of the five-cube. One shore uses the weights ≤1 and the four weight-2 words containing bit 0. The other uses weights ≥4 and the four weight-3 words omitting bit 0. These are disjoint ten-sets and have cross distance at least two. Translate all labels by the same word to set the reference to zero; the distances do not change. The assignment respects all four affine dependencies and thus consists of physical XORs, not arbitrary queries.

Exact replay of all 190 pairs:
```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const K=[25965,4911,11081,1991,15792];
const pc=x=>{let a=0;while(x){x&=x-1;a++}return a};
let d=Infinity;
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
 const z=C[i]^C[j];
 d=Math.min(d, 40-(pc(z&847)&1)+K.reduce((s,m)=>s+(pc(z&m)&1),0));
}
if(d!==41)throw Error(d);
```
Append copies of the 76-read block for all k≥1. This is a physical fixed-query result with repeated reads allowed as in the affine-period optimum; it is not an infinite prime-gap claim. At k=0, five reads are necessary by cardinality; masks 13767,25816,28705,32080,12189 give distinct five-bit words for all 20, and then parity extension gives six at distance two.
