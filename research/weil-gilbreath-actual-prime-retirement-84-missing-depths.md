# Exactly 84 missing binary retirement depths through 134

For half-gaps of consecutive odd primes starting at 3, iterate integer absolute differences, with depth zero the input. Retirement means the first **nonempty** row with all entries at most one. The [earlier right-endpoint check](https://github.com/eliottcassidy2000/math/blob/dd5e07e48aa5857e58e62da5eb9d5f326c3c1ffd/research/weil-gilbreath-actual-prime-binary-retirement-skips-133.md) ruled out depth 133. Recording every right endpoint through depth 133 gives the complete classification through depth 134, over *all* initial prime prefixes:

```
0, 1, 2, 3, 4, 8, 9, 10, 12, 14, 15, 16, 17, 18, 19, 22, 23, 26, 34, 38, 47, 48, 49, 50, 51, 56, 57, 62, 63, 64, 68, 72, 75, 76, 79, 80, 86, 91, 94, 96, 110, 111, 112, 125, 126, 128, 129, 130, 131, 132, 134
```

These 51 depths occur, and the other 84 depths in 0–134 never occur. The longest skipped block is 97–109: depths 96 through 109 all first see a value greater than one at right endpoint 1,357,333, and crossing that right endpoint jumps the retirement depth from 96 to 110. At 3,826,157 another jump goes from 112 to 125.

## Why this finite computation is globally decisive in the stated range

Let R_d be the first right endpoint prime of a depth-d cell >1. A depth-d prefix row is hot iff its last prime is at least R_d, whenever that row exists. A hot cell has a hot parent, so R_d is nondecreasing. Each R_0,...,R_133 was found below ten million, so a later prime cannot change any of those exact minima. For 1<=d<=133, if R_(d−1)=R_d the depth is omitted; if R_(d−1)<R_d, take the prefix ending at R_(d−1). Every first-contact hot packet in this replay starts *after* 3, so the witness prefix has a nonempty row d rather than running out of cells there. Depth zero occurs on the first half-gap alone. Depth 134 occurs at the ten-million cutoff, where row 133 has a hot cell and row 134 has none. There is no inference about attainable depths higher than 134 or about translated prime packets.

Below, the complete sieve and in-place fold establish all minimum endpoints. An independent trial-division check and shrinking integer triangle verify the 134 first-contact packets and their heights. This retains the [named endpoints rather than a global cell count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md), and does not confuse the binary tail with the preceding exact integer carries.

```js
const N=10000000,S=new Uint8Array(N+1),P=[];
for(let d=2;d*d<=N;d++)if(!S[d])
 for(let j=d*d;j<=N;j+=d) S[j]=1;
for(let j=3;j<=N;j+=2)if(!S[j])P.push(j);
const A=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),R=[];
for(let d=0;d<=134;d++){
 let j=0;while(j<A.length-d&&A[j]<2)++j;
 if(j===A.length-d)break;
 R.push([P[j],P[j+d+1],A[j]]);
 for(let i=0;i<A.length-d-1;i++)A[i]=Math.abs(A[i]-A[i+1]);
}
if(R.length!==134||R.some(r=>r[0]===3))throw Error('endpoint count');
let skip=[];
for(let d=1;d<R.length;d++){
 if(R[d-1][1]>R[d][1])throw Error('parent monotonicity');
 if(R[d-1][1]===R[d][1])skip.push(d);
}
const omitted=[5,6,7,11,13,20,21,24,25,27,28,29,30,31,32,33,35,36,37,39,40,41,42,43,44,45,46,52,53,54,55,58,59,60,61,65,66,67,69,70,71,73,74,77,78,81,82,83,84,85,87,88,89,90,92,93,95,97,98,99,100,101,102,103,104,105,106,107,108,109,113,114,115,116,117,118,119,120,121,122,123,124,127,133];
if(JSON.stringify(skip)!==JSON.stringify(omitted))throw Error('depth ledger');
for(let d=0;d<R.length;d++){
 let [lo,hi,h]=R[d], block=[];
 for(let p=lo;p<=hi;p+=2){
  let prime=p>1;
  for(let j=3;prime&&j*j<=p;j+=2)if(p%j===0)prime=false;
  if(prime)block.push(p);
 }
 if(block.length!==d+2||block[0]!==lo||block.at(-1)!==hi)
  throw Error('consecutive prime packet');
 let B=block.slice(1).map((p,i)=>(p-block[i])/2);
 while(B.length>1)B=B.slice(1).map((x,i)=>Math.abs(x-B[i]));
 if(B[0]!==h)throw Error('first-packet height');
}
console.log(R,skip);
```

The missing-depth theorem is not an upper bound on retirement or prime gaps and does not settle the edge recurrence in Gilbreath's conjecture.
